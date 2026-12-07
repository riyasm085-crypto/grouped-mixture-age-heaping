## =====================================================================
## grouped_EM.R
## EM algorithm for finite mixtures of lognormal (L), gamma (G) and
## Weibull (W) components fitted to binned (grouped) age at diagnosis.
##   - E-step: posterior bin-component probabilities tau_bj
##   - M-step: weighted complete-data MLE on Gauss-Legendre pseudo-observations
##   - Final BFGS step on the exact grouped log-likelihood + Hessian
##   - Standard errors: observed information + delta method
##   - Model search over all L/G/W combinations with M <= 4 (34 models)
##   - Admissibility flags, shifted-bin stability, Pearson residuals,
##     parametric bootstrap for the selected model
## Notation follows the manuscript (Sections 4-6).
## =====================================================================

## ---------------- settings ----------------
DATA_FILE   <- "age_counts.csv" # counts by single year of age (see below)
BIN_SCHEME  <- "mixed"        # "mixed" (main), "shifted", "single"
MODELS      <- NULL           # e.g. c("WW", "GWW"); NULL = all 34 models
N_STARTS    <- 20             # random starts per model
N_BOOT      <- 500            # bootstrap replicates for the selected model (0 = skip)
CHECK_SHIFT <- TRUE           # refit near-best models with shifted bins
NQ          <- 20             # Gauss-Legendre nodes per bin
UPPER       <- 120            # truncation of the open bin (98, Inf) for quadrature
MAXIT       <- 5000           # EM iterations
TOL         <- 1e-8           # EM stopping rule on |change in exact ell_G|
SEED        <- 2026
OUT_DIR     <- paste0("EM_results_", BIN_SCHEME)

## admissibility thresholds (Section 6.2)
MIN_PI <- 0.01; MIN_SD <- 5; MIN_HITS <- 3
SHIFT_DPI <- 0.02; SHIFT_DMEAN <- 2; SHIFT_DSD <- 2

EDGES <- list(
  mixed   = c(0:18, seq(23, 98, by = 5), Inf),
  shifted = c(0:20, seq(25, 95, by = 5), 98, Inf),
  single  = c(0:98, Inf))

set.seed(SEED)
dir.create(OUT_DIR, showWarnings = FALSE)

## ---------------- data ----------------
## age_counts.csv: one row per recorded age in completed years (columns age, n);
## age 98 means 98 years and above. A file of individual ages can be used
## instead (.csv or .xlsx with a column 'Age'; 99 = unknown age, dropped).
## The grouped likelihood uses the data only through bin counts, so both
## inputs give identical results.
read_ages <- function(f) {
  d <- if (grepl("\\.xlsx?$", f, ignore.case = TRUE)) as.data.frame(readxl::read_excel(f)) else read.csv(f)
  if (all(c("age", "n") %in% names(d))) return(rep(d$age, d$n))
  a <- as.numeric(d$Age); a[!is.na(a) & a != 99]
}
age <- read_ages(DATA_FILE)
cat("Cases analysed:", length(age), "\n")

gl_nodes <- function(q) {                       # Golub-Welsch
  i <- seq_len(q - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, q, q); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(t = e$values[o], w = 2 * e$vectors[1, o]^2)
}

make_data <- function(age, edges, q = NQ, upper = UPPER) {
  m  <- length(edges) - 1
  nb <- tabulate(findInterval(age, edges), nbins = m)   # [e_{b-1}, e_b)
  lo <- head(edges, -1); hi <- pmin(edges[-1], upper)
  gl <- gl_nodes(q)
  X  <- outer((hi - lo) / 2, gl$t) + (hi + lo) / 2
  WQ <- outer((hi - lo) / 2, gl$w)
  list(nb = nb, n = sum(nb), m = m, edges = edges, X = X, lX = log(X), WQ = WQ)
}

## ---------------- component families ----------------
pfam <- function(f, x, p) suppressWarnings(switch(f,
  L = plnorm(x, p[1], p[2]),
  G = pgamma(x, shape = p[1], rate = p[2]),
  W = pweibull(x, shape = p[1], scale = p[2])))
dfam <- function(f, x, p) suppressWarnings(switch(f,
  L = dlnorm(x, p[1], p[2]),
  G = dgamma(x, shape = p[1], rate = p[2]),
  W = dweibull(x, shape = p[1], scale = p[2])))
par_names <- list(L = c("meanlog", "sdlog"), G = c("shape", "rate"), W = c("shape", "scale"))
comp_moments <- function(f, p) switch(f,
  L = { mu <- exp(p[1] + p[2]^2 / 2); c(mu, mu * sqrt(expm1(p[2]^2))) },
  G = c(p[1] / p[2], sqrt(p[1]) / p[2]),
  W = { g1 <- gamma(1 + 1 / p[1]); c(p[2] * g1, p[2] * sqrt(gamma(1 + 2 / p[1]) - g1^2)) })

## ---------------- likelihood ----------------
Pmat <- function(fams, pars, D)
  matrix(sapply(seq_along(fams), function(j)
    pmax(diff(pfam(fams[j], D$edges, pars[[j]])), 0)), nrow = D$m)

ll_G <- function(fams, pi, pars, D) {
  pb <- as.vector(Pmat(fams, pars, D) %*% pi)
  sum(D$nb[D$nb > 0] * log(pmax(pb[D$nb > 0], 1e-300)))
}

## ---------------- M-step for one component ----------------
mstep <- function(f, X, lX, W, old) {
  pos <- W > 0 & is.finite(W)
  w <- W[pos]; x <- X[pos]; lx <- lX[pos]; N <- sum(w)
  if (N <= 0) return(old)
  lb <- sum(w * lx) / N
  if (f == "L") return(c(lb, sqrt(max(sum(w * (lx - lb)^2) / N, 1e-12))))
  if (f == "G") {
    xb <- sum(w * x) / N; s <- log(xb) - lb
    if (!(s > 1e-12)) return(c(1e6, 1e6 / xb))
    a <- (3 - s + sqrt((s - 3)^2 + 24 * s)) / (12 * s)        # Minka start
    for (it in 1:100) {                                       # Newton on log(alpha)
      g <- log(a) - digamma(a) - s; dg <- 1 - a * trigamma(a)
      anew <- exp(log(a) - g / dg)
      done <- abs(anew - a) < 1e-12 * a; a <- anew
      if (done) break
    }
    return(c(a, a / xb))
  }
  ## Weibull: profile score in k, log-sum-exp for stability
  score <- function(k) {
    lt <- log(w) + k * lx; e <- exp(lt - max(lt))
    1 / k + lb - sum(e * lx) / sum(e)
  }
  lo <- 0.02; hi <- 50
  while (score(hi) > 0 && hi < 1e4) hi <- hi * 2
  k <- if (score(lo) < 0) lo else if (score(hi) > 0) hi else
    uniroot(score, c(lo, hi), tol = 1e-12)$root
  lt <- log(w) + k * lx; mx <- max(lt)
  c(k, exp((mx + log(sum(exp(lt - mx))) - log(N)) / k))
}

## ---------------- one EM iteration ----------------
em_step <- function(fams, pi, pars, D) {
  M <- length(fams)
  num <- sweep(Pmat(fams, pars, D), 2, pi, "*")
  den <- rowSums(num)
  tau <- num / ifelse(den > 0, den, 1)                       # m x M
  Nj  <- colSums(D$nb * tau)
  newpars <- pars
  for (j in 1:M) {
    if (Nj[j] < 1e-8 * D$n) next
    d <- matrix(dfam(fams[j], D$X, pars[[j]]), nrow = D$m) * D$WQ
    d[!is.finite(d)] <- 0
    s <- rowSums(d)
    om <- d / ifelse(s > 0, s, 1); om[s <= 0, ] <- 1 / ncol(d)  # zero-density bins
    newpars[[j]] <- mstep(fams[j], D$X, D$lX, (D$nb * tau[, j]) * om, pars[[j]])
  }
  list(pi = Nj / D$n, pars = newpars)
}

em_fit <- function(fams, pi, pars, D, maxit = MAXIT, tol = TOL) {
  ll <- ll_G(fams, pi, pars, D); it <- 0
  for (it in 1:maxit) {
    st <- em_step(fams, pi, pars, D)
    if (any(!is.finite(c(st$pi, unlist(st$pars))))) break
    ll_new <- ll_G(fams, st$pi, st$pars, D)
    if (!is.finite(ll_new)) break
    pi <- st$pi; pars <- st$pars
    conv <- abs(ll_new - ll) < tol; ll <- ll_new
    if (conv) break
  }
  list(pi = pi, pars = pars, ll = ll, iter = it)
}

## ---------------- unconstrained scale (Section 6.1) ----------------
pack <- function(fams, pi, pars) {
  M <- length(fams); pi <- pmax(pi, 1e-10); pi <- pi / sum(pi)
  th <- if (M > 1) log(pi[-M] / pi[M]) else numeric(0)
  for (j in 1:M) th <- c(th, if (fams[j] == "L")
    c(pars[[j]][1], log(pars[[j]][2])) else log(pars[[j]]))
  th
}
unpack <- function(fams, th) {
  M <- length(fams); a <- if (M > 1) c(th[seq_len(M - 1)], 0) else 0
  pi <- exp(a - max(a)); pi <- pi / sum(pi)
  k <- M - 1; pars <- vector("list", M)
  for (j in 1:M) {
    v <- th[k + 1:2]; k <- k + 2
    pars[[j]] <- if (fams[j] == "L") c(v[1], exp(v[2])) else exp(v)
  }
  list(pi = pi, pars = pars)
}
negll <- function(th, fams, D) {
  u <- unpack(fams, th)
  v <- -ll_G(fams, u$pi, u$pars, D)
  if (is.finite(v)) v else 1e10
}
natural <- function(th, fams) {
  u <- unpack(fams, th)
  unlist(lapply(seq_along(fams), function(j)
    c(u$pi[j], u$pars[[j]], comp_moments(fams[j], u$pars[[j]]))))
}
natural_names <- function(fams)
  unlist(lapply(seq_along(fams), function(j)
    paste0("C", j, fams[j], "_", c("pi", par_names[[fams[j]]], "mean", "sd"))))

## ---------------- labels ----------------
order_labels <- function(fams, pi, pars) {
  key <- sapply(seq_along(fams), function(j) comp_moments(fams[j], pars[[j]])[1])
  o <- order(match(fams, c("L", "G", "W")), key)
  list(pi = pi[o], pars = pars[o])
}

## ---------------- starting values ----------------
mm <- function(f, m, v) switch(f,
  L = { s2 <- log(1 + v / m^2); c(log(m) - s2 / 2, sqrt(s2)) },
  G = c(m^2 / v, m / v),
  W = { k <- min(max((sqrt(v) / m)^-1.086, 0.3), 30); c(k, m / gamma(1 + 1 / k)) })

start_vals <- function(fams, D) {
  M <- length(fams)
  mid <- (head(D$edges, -1) + pmin(D$edges[-1], 100)) / 2
  wid2 <- (pmin(D$edges[-1], 100) - head(D$edges, -1))^2 / 12
  pc <- (cumsum(D$nb) - D$nb / 2) / D$n
  for (tries in 1:50) {
    cuts <- sort(runif(M - 1, 0.02, 0.98))
    seg <- findInterval(pc, c(-Inf, cuts, Inf))
    if (length(unique(seg[D$nb > 0])) == M) break
  }
  perm <- sample(M); pi <- numeric(M); pars <- vector("list", M)
  for (s in 1:M) {
    idx <- seg == s; w <- D$nb[idx]; if (sum(w) == 0) { idx <- rep(TRUE, D$m); w <- D$nb }
    m <- sum(w * mid[idx]) / sum(w)
    v <- max(sum(w * ((mid[idx] - m)^2 + wid2[idx])) / sum(w), 4)
    j <- perm[s]; pars[[j]] <- mm(fams[j], m, v); pi[j] <- max(sum(w) / D$n, 0.01)
  }
  list(pi = pi / sum(pi), pars = pars)
}

## ---------------- fit one model ----------------
polish <- function(fams, fit, D) {
  th0 <- pack(fams, fit$pi, fit$pars)
  op <- tryCatch(optim(th0, negll, fams = fams, D = D, method = "BFGS",
                       control = list(maxit = 2000, reltol = 1e-14)),
                 error = function(e) NULL)
  if (is.null(op) || -op$value < fit$ll - 1e-9) return(list(th = th0, ll = fit$ll))
  list(th = op$par, ll = -op$value)
}

fit_model <- function(fams, D, n_starts = N_STARTS, init = NULL) {
  fits <- list()
  if (!is.null(init)) fits[[1]] <- tryCatch(em_fit(fams, init$pi, init$pars, D),
                                            error = function(e) NULL)
  for (s in seq_len(n_starts)) {
    sv <- start_vals(fams, D)
    fits[[length(fits) + 1]] <- tryCatch(em_fit(fams, sv$pi, sv$pars, D),
                                         error = function(e) NULL)
  }
  fits <- Filter(Negate(is.null), fits)
  lls <- sapply(fits, `[[`, "ll"); best <- fits[[which.max(lls)]]
  pol <- polish(fams, best, D)
  u <- unpack(fams, pol$th); u <- order_labels(fams, u$pi, u$pars)
  th <- pack(fams, u$pi, u$pars)
  H <- tryCatch(optimHess(th, negll, fams = fams, D = D), error = function(e) NULL)
  ev <- if (is.null(H)) NA else min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
  list(fams = fams, pi = u$pi, pars = u$pars, th = th, ll_em = max(lls), ll = pol$ll,
       iter = best$iter, n_hit = sum(lls >= max(lls) - 0.1), n_ok = length(lls),
       H = H, hess_pd = isTRUE(ev > 0))
}

## ---------------- standard errors (observed information + delta method) ----------------
num_jac <- function(fun, th) {
  f0 <- fun(th); J <- matrix(0, length(f0), length(th))
  for (i in seq_along(th)) {
    h <- 1e-5 * max(1, abs(th[i])); tp <- th; tm <- th
    tp[i] <- tp[i] + h; tm[i] <- tm[i] - h
    J[, i] <- (fun(tp) - fun(tm)) / (2 * h)
  }
  J
}
estimates_table <- function(fit) {
  fams <- fit$fams; est <- natural(fit$th, fams); nm <- natural_names(fams)
  V <- if (fit$hess_pd) solve(fit$H) else NULL
  se <- if (is.null(V)) rep(NA, length(est)) else {
    J <- num_jac(function(t) natural(t, fams), fit$th)
    sqrt(pmax(diag(J %*% V %*% t(J)), 0)) }
  z <- qnorm(0.975); lo <- hi <- rep(NA, length(est))
  for (i in seq_along(est)) {
    if (grepl("_pi$", nm[i])) {                               # logit scale
      l <- qlogis(est[i]); s <- se[i] / (est[i] * (1 - est[i]))
      lo[i] <- plogis(l - z * s); hi[i] <- plogis(l + z * s)
    } else if (grepl("meanlog", nm[i])) {
      lo[i] <- est[i] - z * se[i]; hi[i] <- est[i] + z * se[i]
    } else {                                                  # log scale
      s <- se[i] / est[i]; lo[i] <- est[i] * exp(-z * s); hi[i] <- est[i] * exp(z * s)
    }
  }
  data.frame(quantity = nm, estimate = est, se = se, lower95 = lo, upper95 = hi)
}

## ---------------- residuals (Section 6.3) ----------------
residual_table <- function(fit, D) {
  pb <- as.vector(Pmat(fit$fams, fit$pars, D) %*% fit$pi); E <- D$n * pb
  lo <- head(D$edges, -1); hi <- D$edges[-1]
  data.frame(bin = ifelse(is.finite(hi), paste0(lo, "-", hi - 1), paste0(lo, "+")),
             observed = D$nb, expected = E, pearson = (D$nb - E) / sqrt(E))
}

## ---------------- label matching for bootstrap / comparisons ----------------
perms <- function(n) if (n == 1) matrix(1L) else
  do.call(rbind, lapply(1:n, function(i) { p <- perms(n - 1); cbind(i, p + (p >= i)) }))
summ <- function(fams, pi, pars) sapply(seq_along(fams), function(j)
  c(pi[j], comp_moments(fams[j], pars[[j]])))                # 3 x M: pi, mean, sd
align <- function(fams, ref, pi, pars) {
  P <- perms(length(fams)); P <- P[apply(P, 1, function(p) all(fams[p] == fams)), , drop = FALSE]
  R <- summ(fams, ref$pi, ref$pars); sc <- c(0.05, 10, 10)
  d <- apply(P, 1, function(p) sum(((summ(fams, pi[p], pars[p]) - R) / sc)^2))
  p <- P[which.min(d), ]; list(pi = pi[p], pars = pars[p])
}

## ---------------- model list ----------------
all_models <- function(maxM = 4) {
  out <- c()
  for (M in 1:maxM) {
    g <- expand.grid(rep(list(c("L", "G", "W")), M), stringsAsFactors = FALSE)
    out <- c(out, unique(apply(g, 1, function(r) paste(sort(factor(r, c("L", "G", "W"))), collapse = ""))))
  }
  out
}
models <- if (is.null(MODELS)) all_models() else MODELS
cat("Models to fit:", length(models), "\n")

## ---------------- search ----------------
D  <- make_data(age, EDGES[[BIN_SCHEME]])
DS <- make_data(age, EDGES[["shifted"]])
cat("Bins:", D$m, "  n =", D$n, "\n")

fits <- list(); rows <- list()
for (mod in models) {
  t0 <- Sys.time(); fams <- strsplit(mod, "")[[1]]; M <- length(fams)
  f <- fit_model(fams, D); fits[[mod]] <- f
  S <- summ(fams, f$pi, f$pars); p <- 3 * M - 1
  rows[[mod]] <- data.frame(model = mod, M = M, p = p, ll_EM = f$ll_em, ll = f$ll,
    BIC = -2 * f$ll + p * log(D$n), AIC = -2 * f$ll + 2 * p, em_iter = f$iter,
    n_hit = f$n_hit, n_starts_ok = f$n_ok, min_pi = min(S[1, ]), min_sd = min(S[3, ]),
    hess_pd = f$hess_pd)
  cat(sprintf("%-5s ll = %.3f  (EM %.3f)  BIC = %.2f  hits = %d  [%.1f s]\n", mod, f$ll,
              f$ll_em, rows[[mod]]$BIC, f$n_hit, as.numeric(Sys.time() - t0, units = "secs")))
}
tab <- do.call(rbind, rows); tab$dBIC <- tab$BIC - min(tab$BIC)

## shifted-bin stability for models within 20 BIC units of the best
tab$shift_stable <- NA
if (CHECK_SHIFT && BIN_SCHEME == "mixed") {
  for (mod in tab$model[tab$dBIC <= 20]) {
    f <- fits[[mod]]; fams <- f$fams
    g <- fit_model(fams, DS, init = list(pi = f$pi, pars = f$pars))
    a <- align(fams, f, g$pi, g$pars)
    d <- abs(summ(fams, a$pi, a$pars) - summ(fams, f$pi, f$pars))
    tab$shift_stable[tab$model == mod] <-
      all(d[1, ] <= SHIFT_DPI) && all(d[2, ] <= SHIFT_DMEAN) && all(d[3, ] <= SHIFT_DSD)
  }
}
tab$admissible <- tab$min_pi >= MIN_PI & tab$min_sd >= MIN_SD & tab$n_hit >= MIN_HITS &
  tab$hess_pd & (is.na(tab$shift_stable) | tab$shift_stable)
tab <- tab[order(tab$BIC), ]
write.csv(tab, file.path(OUT_DIR, "model_search.csv"), row.names = FALSE)
print(head(tab, 10), digits = 6)

best_all <- tab$model[1]
sel <- if (any(tab$admissible)) tab$model[tab$admissible][1] else best_all
cat("\nLowest BIC overall:", best_all, "   Selected (admissible):", sel, "\n")

for (mod in unique(c(sel, best_all))) {
  write.csv(estimates_table(fits[[mod]]), file.path(OUT_DIR, paste0("estimates_", mod, ".csv")), row.names = FALSE)
  write.csv(residual_table(fits[[mod]], D), file.path(OUT_DIR, paste0("residuals_", mod, ".csv")), row.names = FALSE)
}

## ---------------- parametric bootstrap for the selected model ----------------
if (N_BOOT > 0) {
  f <- fits[[sel]]; fams <- f$fams
  pb <- as.vector(Pmat(fams, f$pars, D) %*% f$pi)
  B <- matrix(NA, N_BOOT, 5 * length(fams))
  for (r in 1:N_BOOT) {
    Db <- D; Db$nb <- as.vector(rmultinom(1, D$n, pb))
    e <- tryCatch(em_fit(fams, f$pi, f$pars, Db), error = function(err) NULL)
    if (is.null(e)) next
    u <- unpack(fams, polish(fams, e, Db)$th); a <- align(fams, f, u$pi, u$pars)
    B[r, ] <- natural(pack(fams, a$pi, a$pars), fams)
    if (r %% 50 == 0) cat("bootstrap", r, "\n")
  }
  est <- estimates_table(f)
  est$boot_se <- apply(B, 2, sd, na.rm = TRUE)
  est$boot_lower95 <- apply(B, 2, quantile, 0.025, na.rm = TRUE)
  est$boot_upper95 <- apply(B, 2, quantile, 0.975, na.rm = TRUE)
  write.csv(est, file.path(OUT_DIR, paste0("estimates_", sel, ".csv")), row.names = FALSE)
}
cat("\nDone. Results in", OUT_DIR, "\n")
