## =====================================================================
## simulation_study.R  (Section 7 of the manuscript; ADEMP structure)
##
## Aim:  compare three likelihoods for mixtures fitted to age recorded in
##       completed years with heaping on ages ending in 0 and 5:
##         M1 density likelihood on recorded ages   (infants set to 0.5)
##         M2 interval likelihood, one-year bins     (0,1,...,98,Inf)
##         M3 grouped likelihood, mixed bins          (0..18,23,...,98,Inf)
## DGM:  G+W mixture with the parameters fitted to the registry data;
##       heaping probability h; sample size n.
## Estimands: young-component weight, young mean, main mean, main SD.
## Performance: bias, empirical SE, model SE, coverage, RMSE (+ MC SEs),
##       degeneracy, and how often BIC picks the true M = 2 among
##       {W, G+W, G+W+W}.
## =====================================================================

library(parallel)

## ---------------- settings ----------------
N_REP     <- 500
N_GRID    <- c(1000, 5000, 17548)
H_GRID    <- c(0, 0.08, 0.15)
METHODS   <- c("M1_density", "M2_single", "M3_grouped")
N_STARTS  <- 3        # random starts per fit, in addition to the true values
N_CORES   <- max(1, detectCores() - 1)
SEED      <- 20261205
OUT_DIR   <- "simulation_results"
if (!exists("RUN_SIMULATION")) RUN_SIMULATION <- TRUE   # set FALSE before source() to only define the functions
NQ <- c(M2_single = 6, M3_grouped = 20); UPPER <- 120; MAXIT <- 2000; TOL <- 1e-8
MAXIT_SEL <- 1000      # EM iterations for the W and G+W+W fits used only for BIC

TRUTH <- list(fams = c("G", "W"), pi = c(0.035686, 0.964314),
              pars = list(c(1.347491, 0.056806), c(5.302201, 66.777344)))
EDGES <- list(M2_single  = c(0:98, Inf),
              M3_grouped = c(0:18, seq(23, 98, by = 5), Inf))
CANDIDATES <- list(W = "W", GW = c("G", "W"), GWW = c("G", "W", "W"))

## ---------------- data generation ----------------
simulate_ages <- function(n, h) {
  z <- runif(n) < TRUTH$pi[1]
  y <- numeric(n)
  y[z]  <- rgamma(sum(z), shape = TRUTH$pars[[1]][1], rate = TRUTH$pars[[1]][2])
  y[!z] <- rweibull(sum(!z), shape = TRUTH$pars[[2]][1], scale = TRUTH$pars[[2]][2])
  a <- pmin(floor(y), 98)                          # completed years; 98 = 98+
  heap <- a >= 18 & a <= 97 & runif(n) < h         # heaping in adulthood
  r <- a %% 5
  a[heap] <- ifelse(r[heap] <= 2, a[heap] - r[heap], a[heap] + 5 - r[heap])
  a
}
whipple <- function(a) { b <- a[a >= 23 & a <= 62]; 500 * mean(b %% 5 == 0) }

## ---------------- families ----------------
pfam <- function(f, x, p) suppressWarnings(switch(f,
  L = plnorm(x, p[1], p[2]), G = pgamma(x, shape = p[1], rate = p[2]),
  W = pweibull(x, shape = p[1], scale = p[2])))
dfam <- function(f, x, p) suppressWarnings(switch(f,
  L = dlnorm(x, p[1], p[2]), G = dgamma(x, shape = p[1], rate = p[2]),
  W = dweibull(x, shape = p[1], scale = p[2])))
comp_moments <- function(f, p) switch(f,
  L = { mu <- exp(p[1] + p[2]^2 / 2); c(mu, mu * sqrt(expm1(p[2]^2))) },
  G = c(p[1] / p[2], sqrt(p[1]) / p[2]),
  W = { g1 <- gamma(1 + 1 / p[1]); c(p[2] * g1, p[2] * sqrt(gamma(1 + 2 / p[1]) - g1^2)) })

## ---------------- data objects ----------------
gl_nodes <- function(q) {
  i <- seq_len(q - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, q, q); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(t = e$values[o], w = 2 * e$vectors[1, o]^2)
}
make_grouped <- function(a, edges, q) {
  GL <- gl_nodes(q)
  m <- length(edges) - 1
  nb <- tabulate(findInterval(a, edges), nbins = m)
  lo <- head(edges, -1); hi <- pmin(edges[-1], UPPER)
  X <- outer((hi - lo) / 2, GL$t) + (hi + lo) / 2
  list(type = "grouped", nb = nb, n = sum(nb), m = m, edges = edges,
       X = X, lX = log(X), WQ = outer((hi - lo) / 2, GL$w))
}
make_density <- function(a) {
  x <- a; x[x == 0] <- 0.5
  tb <- table(x)
  list(type = "density", x = as.numeric(names(tb)), cnt = as.numeric(tb), n = length(a))
}

## ---------------- likelihoods ----------------
Pmat <- function(fams, pars, D)
  matrix(sapply(seq_along(fams), function(j)
    pmax(diff(pfam(fams[j], D$edges, pars[[j]])), 0)), nrow = D$m)
Dmat <- function(fams, pars, D)
  matrix(sapply(seq_along(fams), function(j) dfam(fams[j], D$x, pars[[j]])), nrow = length(D$x))
loglik <- function(fams, pi, pars, D) {
  if (D$type == "grouped") {
    pb <- as.vector(Pmat(fams, pars, D) %*% pi); k <- D$nb > 0
    sum(D$nb[k] * log(pmax(pb[k], 1e-300)))
  } else {
    f <- as.vector(Dmat(fams, pars, D) %*% pi)
    sum(D$cnt * log(pmax(f, 1e-300)))
  }
}

## ---------------- M-step ----------------
mstep <- function(f, X, lX, W, old) {
  pos <- W > 0 & is.finite(W); w <- W[pos]; x <- X[pos]; lx <- lX[pos]; N <- sum(w)
  if (N <= 0) return(old)
  lb <- sum(w * lx) / N
  if (f == "L") return(c(lb, sqrt(max(sum(w * (lx - lb)^2) / N, 1e-12))))
  if (f == "G") {
    xb <- sum(w * x) / N; s <- log(xb) - lb
    if (!(s > 1e-12)) return(c(1e6, 1e6 / xb))
    a <- (3 - s + sqrt((s - 3)^2 + 24 * s)) / (12 * s)
    for (it in 1:100) {
      g <- log(a) - digamma(a) - s; dg <- 1 - a * trigamma(a)
      anew <- exp(log(a) - g / dg); done <- abs(anew - a) < 1e-12 * a; a <- anew
      if (done) break
    }
    return(c(a, a / xb))
  }
  score <- function(k) { lt <- log(w) + k * lx; e <- exp(lt - max(lt)); 1 / k + lb - sum(e * lx) / sum(e) }
  lo <- 0.02; hi <- 50
  while (score(hi) > 0 && hi < 1e4) hi <- hi * 2
  k <- if (score(lo) < 0) lo else if (score(hi) > 0) hi else uniroot(score, c(lo, hi), tol = 1e-12)$root
  lt <- log(w) + k * lx; mx <- max(lt)
  c(k, exp((mx + log(sum(exp(lt - mx))) - log(N)) / k))
}

## ---------------- EM (grouped or density) ----------------
em_step <- function(fams, pi, pars, D) {
  M <- length(fams); newpars <- pars
  if (D$type == "grouped") {
    num <- sweep(Pmat(fams, pars, D), 2, pi, "*"); den <- rowSums(num)
    tau <- num / ifelse(den > 0, den, 1); Nj <- colSums(D$nb * tau)
    for (j in 1:M) {
      if (Nj[j] < 1e-8 * D$n) next
      d <- matrix(dfam(fams[j], D$X, pars[[j]]), nrow = D$m) * D$WQ; d[!is.finite(d)] <- 0
      s <- rowSums(d); om <- d / ifelse(s > 0, s, 1); om[s <= 0, ] <- 1 / ncol(d)
      newpars[[j]] <- mstep(fams[j], D$X, D$lX, (D$nb * tau[, j]) * om, pars[[j]])
    }
  } else {
    num <- sweep(Dmat(fams, pars, D), 2, pi, "*"); num[!is.finite(num)] <- 0
    den <- rowSums(num); tau <- num / ifelse(den > 0, den, 1); Nj <- colSums(D$cnt * tau)
    for (j in 1:M) {
      if (Nj[j] < 1e-8 * D$n) next
      newpars[[j]] <- mstep(fams[j], D$x, log(D$x), D$cnt * tau[, j], pars[[j]])
    }
  }
  list(pi = Nj / D$n, pars = newpars)
}
em_fit <- function(fams, pi, pars, D, maxit = MAXIT) {
  ll <- loglik(fams, pi, pars, D); it <- 0
  for (it in 1:maxit) {
    st <- em_step(fams, pi, pars, D)
    if (any(!is.finite(c(st$pi, unlist(st$pars))))) break
    ll_new <- loglik(fams, st$pi, st$pars, D); if (!is.finite(ll_new)) break
    pi <- st$pi; pars <- st$pars; conv <- abs(ll_new - ll) < TOL; ll <- ll_new
    if (conv) break
  }
  list(pi = pi, pars = pars, ll = ll, iter = it, converged = it < maxit)
}

## ---------------- unconstrained scale ----------------
pack <- function(fams, pi, pars) {
  M <- length(fams); pi <- pmax(pi, 1e-10); pi <- pi / sum(pi)
  th <- if (M > 1) log(pi[-M] / pi[M]) else numeric(0)
  for (j in 1:M) th <- c(th, if (fams[j] == "L") c(pars[[j]][1], log(pars[[j]][2])) else log(pars[[j]]))
  th
}
unpack <- function(fams, th) {
  M <- length(fams); a <- if (M > 1) c(th[seq_len(M - 1)], 0) else 0
  pi <- exp(a - max(a)); pi <- pi / sum(pi); k <- M - 1; pars <- vector("list", M)
  for (j in 1:M) { v <- th[k + 1:2]; k <- k + 2; pars[[j]] <- if (fams[j] == "L") c(v[1], exp(v[2])) else exp(v) }
  list(pi = pi, pars = pars)
}
negll <- function(th, fams, D) { u <- unpack(fams, th); v <- -loglik(fams, u$pi, u$pars, D); if (is.finite(v)) v else 1e10 }

## estimands of the G+W model: young weight, young mean, main mean, main SD
estimands <- function(th) {
  u <- unpack(c("G", "W"), th)
  m1 <- comp_moments("G", u$pars[[1]]); m2 <- comp_moments("W", u$pars[[2]])
  c(pi_young = u$pi[1], mean_young = m1[1], mean_main = m2[1], sd_main = m2[2])
}
TRUE_EST <- estimands(pack(TRUTH$fams, TRUTH$pi, TRUTH$pars))

## ---------------- starting values ----------------
mm <- function(f, m, v) switch(f,
  L = { s2 <- log(1 + v / m^2); c(log(m) - s2 / 2, sqrt(s2)) },
  G = c(m^2 / v, m / v),
  W = { k <- min(max((sqrt(v) / m)^-1.086, 0.3), 30); c(k, m / gamma(1 + 1 / k)) })
random_start <- function(fams, a) {
  M <- length(fams); x <- sort(a + runif(length(a))); n <- length(x)
  cuts <- c(0, sort(sample(2:(n - 1), M - 1)), n)
  perm <- sample(M); pi <- numeric(M); pars <- vector("list", M)
  for (s in 1:M) {
    seg <- x[(cuts[s] + 1):cuts[s + 1]]; j <- perm[s]
    pars[[j]] <- mm(fams[j], mean(seg), max(var(seg), 4)); pi[j] <- max(length(seg) / n, 0.01)
  }
  list(pi = pi / sum(pi), pars = pars)
}
truth_start <- function(fams) {      # true values; an extra component starts near 65
  if (length(fams) == 1) return(list(pi = 1, pars = list(TRUTH$pars[[2]])))
  if (length(fams) == 2) return(TRUTH)
  list(pi = c(0.035, 0.915, 0.05), pars = list(TRUTH$pars[[1]], TRUTH$pars[[2]], c(30, 65 / 0.98)))
}

fit_best <- function(fams, D, a, n_starts = N_STARTS, maxit = MAXIT) {
  starts <- c(list(truth_start(fams)), replicate(n_starts, random_start(fams, a), simplify = FALSE))
  fits <- lapply(starts, function(s) tryCatch(em_fit(fams, s$pi, s$pars, D, maxit), error = function(e) NULL))
  fits <- Filter(function(f) !is.null(f) && is.finite(f$ll), fits)
  if (length(fits) == 0) return(NULL)
  fits[[which.max(sapply(fits, `[[`, "ll"))]]
}

## ---------------- one replicate: all methods ----------------
one_rep <- function(r, n, h) {
  set.seed(SEED + 100000 * match(n, N_GRID) + 10000 * match(h, H_GRID) + r)
  a <- simulate_ages(n, h)
  out <- list()
  for (meth in METHODS) {
    D <- if (meth == "M1_density") make_density(a) else make_grouped(a, EDGES[[meth]], NQ[[meth]])
    ## G+W fit (true model): full multistart
    f <- fit_best(c("G", "W"), D, a)
    ## W and G+W+W fits, used only for BIC: truth-based start + 1 random start
    fW   <- fit_best("W", D, a, n_starts = 0, maxit = MAXIT_SEL)
    fGWW <- fit_best(c("G", "W", "W"), D, a, n_starts = 1, maxit = MAXIT_SEL)
    llv <- c(W = if (is.null(fW)) NA else fW$ll, GW = if (is.null(f)) NA else f$ll,
             GWW = if (is.null(fGWW)) NA else fGWW$ll)
    bic <- -2 * llv + c(2, 5, 8) * log(n)
    est <- se <- rep(NA, 4); conv <- FALSE; degen <- NA; swapped <- NA
    if (!is.null(f)) {
      th <- pack(c("G", "W"), f$pi, f$pars)
      op <- tryCatch(optim(th, negll, fams = c("G", "W"), D = D, method = "BFGS",
                           control = list(maxit = 1000, reltol = 1e-12)), error = function(e) NULL)
      if (!is.null(op) && -op$value >= f$ll - 1e-9) { th <- op$par; bic["GW"] <- 2 * op$value + 5 * log(n) }
      est <- estimands(th)
      H <- tryCatch(optimHess(th, negll, fams = c("G", "W"), D = D), error = function(e) NULL)
      if (!is.null(H) && all(is.finite(H)) && min(eigen(H, TRUE, only.values = TRUE)$values) > 0) {
        V <- solve(H); J <- matrix(0, 4, length(th))
        for (i in seq_along(th)) { e <- 1e-5 * max(1, abs(th[i])); tp <- th; tm <- th
          tp[i] <- tp[i] + e; tm[i] <- tm[i] - e; J[, i] <- (estimands(tp) - estimands(tm)) / (2 * e) }
        se <- sqrt(pmax(diag(J %*% V %*% t(J)), 0))
      }
      conv <- f$converged
      u <- unpack(c("G", "W"), th)
      degen <- min(comp_moments("G", u$pars[[1]])[2], comp_moments("W", u$pars[[2]])[2]) < 1
      swapped <- comp_moments("G", u$pars[[1]])[1] > comp_moments("W", u$pars[[2]])[1]
      if (swapped) { est[] <- NA; se[] <- NA }   # gamma took the main component
    }
    out[[meth]] <- data.frame(n = n, h = h, rep = r, method = meth, whipple = whipple(a),
      t(setNames(est, names(TRUE_EST))), t(setNames(se, paste0("se_", names(TRUE_EST)))),
      converged = conv, degenerate = degen, swapped = swapped,
      bic_W = bic["W"], bic_GW = bic["GW"], bic_GWW = bic["GWW"],
      selected = names(CANDIDATES)[which.min(bic)], check.names = FALSE)
  }
  do.call(rbind, out)
}

## ---------------- performance measures (Morris et al. 2019) ----------------
performance <- function(raw) {
  z <- qnorm(0.975); res <- list()
  for (key in unique(paste(raw$n, raw$h, raw$method))) {
    d <- raw[paste(raw$n, raw$h, raw$method) == key, ]
    for (q in names(TRUE_EST)) {
      th <- d[[q]]; s <- d[[paste0("se_", q)]]; tr <- TRUE_EST[[q]]; ok <- is.finite(th)
      k <- sum(ok); emp <- sd(th[ok]); bias <- mean(th[ok]) - tr
      cov_ok <- ok & is.finite(s)
      if (q == "pi_young") {           # logit-scale interval, as in the paper
        l <- qlogis(th[cov_ok]); sl <- s[cov_ok] / (th[cov_ok] * (1 - th[cov_ok]))
        lo <- plogis(l - z * sl); hi <- plogis(l + z * sl)
      } else {                          # log-scale interval
        sl <- s[cov_ok] / th[cov_ok]; lo <- th[cov_ok] * exp(-z * sl); hi <- th[cov_ok] * exp(z * sl)
      }
      cover <- mean(lo <= tr & tr <= hi)
      res[[length(res) + 1]] <- data.frame(n = d$n[1], h = d$h[1], method = d$method[1],
        estimand = q, truth = tr, n_valid = k,
        bias = bias, bias_mcse = emp / sqrt(k), rel_bias_pct = 100 * bias / tr,
        emp_se = emp, model_se = sqrt(mean(s[cov_ok]^2)), se_ratio = sqrt(mean(s[cov_ok]^2)) / emp,
        rmse = sqrt(mean((th[ok] - tr)^2)),
        coverage = cover, coverage_mcse = sqrt(cover * (1 - cover) / sum(cov_ok)),
        converged = mean(d$converged, na.rm = TRUE), degenerate = mean(d$degenerate, na.rm = TRUE),
        swapped = mean(d$swapped, na.rm = TRUE),
        sel_W = mean(d$selected == "W"), sel_GW = mean(d$selected == "GW"), sel_GWW = mean(d$selected == "GWW"),
        whipple = mean(d$whipple))
    }
  }
  do.call(rbind, res)
}

## ---------------- run ----------------
if (RUN_SIMULATION) {
  dir.create(OUT_DIR, showWarnings = FALSE)
  scen <- expand.grid(n = N_GRID, h = H_GRID)
  cl <- makeCluster(N_CORES)
  clusterExport(cl, ls())
  all_raw <- list()
  for (s in seq_len(nrow(scen))) {
    t0 <- Sys.time(); n <- scen$n[s]; h <- scen$h[s]
    raw <- do.call(rbind, parLapply(cl, seq_len(N_REP), function(r, n, h) one_rep(r, n, h), n = n, h = h))
    write.csv(raw, file.path(OUT_DIR, sprintf("raw_n%d_h%.2f.csv", n, h)), row.names = FALSE)
    all_raw[[s]] <- raw
    cat(sprintf("n = %5d  h = %.2f  done in %.1f min\n", n, h, as.numeric(Sys.time() - t0, units = "mins")))
  }
  stopCluster(cl)
  raw <- do.call(rbind, all_raw)
  write.csv(raw, file.path(OUT_DIR, "sim_raw_all.csv"), row.names = FALSE)
  perf <- performance(raw)
  write.csv(perf, file.path(OUT_DIR, "sim_performance.csv"), row.names = FALSE)
  cat("Done. Results in", OUT_DIR, "\n")
}
