## =====================================================================
## supplementary_analyses.R
## Reproduces the analyses of the paper that are not part of the model
## search (grouped_EM.R) or the simulation study (simulation_study.R):
##   1. Heaping summaries of Section 2 (Whipple's index, digit preference)
##   2. Divergence of the density likelihood (Section 4.1, Table S16)
##   3. Alternative families for the main component (Section 8.3, Table S15)
##   4. Sensitivity of model selection to the admissibility thresholds
##      (Section S7, Table S5) - needs EM_results_mixed/model_search.csv,
##      produced by grouped_EM.R with BIN_SCHEME <- "mixed"
## Input: age_counts.csv. Output: folder supplementary_results/.
## =====================================================================

counts <- read.csv("age_counts.csv")
age <- rep(counts$age, counts$n)
n <- length(age)
SUPP_DIR <- "supplementary_results"
dir.create(SUPP_DIR, showWarnings = FALSE)
cat("Cases:", n, "\n")

## ---------------- 1. heaping summaries ----------------
w <- age[age >= 23 & age <= 62]
b <- age[age >= 30 & age <= 89]
heap <- data.frame(
  quantity = c("Whipple index, ages 23-62", "% ending in 0, ages 30-89", "% ending in 5, ages 30-89",
               "cases at age 64", "cases at age 65", "cases at age 66", "cases at age 41", "cases at age 42"),
  value = c(500 * mean(w %% 5 == 0), 100 * mean(b %% 10 == 0), 100 * mean(b %% 10 == 5),
            sapply(c(64, 65, 66, 41, 42), function(a) sum(age == a))))
write.csv(heap, file.path(SUPP_DIR, "heaping_summary.csv"), row.names = FALSE)
print(heap, digits = 4)

## Functions shared with the simulation study (EM for density and grouped data)
RUN_SIMULATION <- FALSE
source("simulation_study.R")

## ---------------- 2. divergence of the density likelihood ----------------
D <- make_density(age)                 # recorded ages treated as exact; age 0 set to 0.5
best <- NULL; set.seed(2)
for (s in 1:6) {
  st <- if (s == 1) TRUTH else random_start(c("G", "W"), age)
  f <- em_fit(c("G", "W"), st$pi, st$pars, D, maxit = 5000)
  if (is.null(best) || f$ll > best$ll) best <- f
}
sds <- c(Inf, 1, 0.1, 0.01, 0.001)    # SD (years) of a gamma component fixed at age 65
llD <- sapply(sds, function(sd) {
  if (is.infinite(sd)) return(best$ll)
  sp <- c((65 / sd)^2, 65 / sd^2); pi <- c(0.034, 0.916, 0.05)
  pars <- list(best$pars[[1]], best$pars[[2]], sp)
  for (it in 1:3000) { st <- em_step(c("G", "W", "G"), pi, pars, D); pi <- st$pi; pars <- st$pars; pars[[3]] <- sp }
  loglik(c("G", "W", "G"), pi, pars, D)
})
dens <- data.frame(spike_sd = sds, model = ifelse(is.infinite(sds), "G+W (no spike)", "G+W + gamma spike at 65"), ll_D = llD)
write.csv(dens, file.path(SUPP_DIR, "density_divergence_profile.csv"), row.names = FALSE)
print(dens, digits = 8)

## ---------------- 3. alternative families for the main component ----------------
edges <- c(0:18, seq(23, 98, by = 5), Inf)
nb <- tabulate(findInterval(age, edges), nbins = length(edges) - 1)
trunc0 <- function(Fx, F0) pmax((Fx - F0) / (1 - F0), 0)
fam <- list(
  Weibull   = list(np = 2, cdf = function(x, p) pweibull(x, p[1], p[2]), tr = exp, start = c(5.3, 66.8)),
  Gamma     = list(np = 2, cdf = function(x, p) pgamma(x, p[1], p[2]), tr = exp, start = c(20, 20 / 61.5)),
  Lognormal = list(np = 2, cdf = function(x, p) plnorm(x, p[1], p[2]), tr = function(v) c(v[1], exp(v[2])), start = c(4.1, 0.25)),
  Normal    = list(np = 2, cdf = function(x, p) trunc0(pnorm(x, p[1], p[2]), pnorm(0, p[1], p[2])), tr = function(v) c(v[1], exp(v[2])), start = c(61.5, 13.4)),
  Logistic  = list(np = 2, cdf = function(x, p) trunc0(plogis(x, p[1], p[2]), plogis(0, p[1], p[2])), tr = function(v) c(v[1], exp(v[2])), start = c(62, 7.5)),
  `Gumbel (minimum)` = list(np = 2, cdf = function(x, p) { G <- function(z) 1 - exp(-exp((z - p[1]) / p[2])); trunc0(G(x), G(0)) },
                            tr = function(v) c(v[1], exp(v[2])), start = c(68, 11)),
  `Log-logistic` = list(np = 2, cdf = function(x, p) 1 / (1 + (x / p[1])^(-p[2])), tr = exp, start = c(62, 8)),
  `Exponentiated Weibull` = list(np = 3, cdf = function(x, p) (1 - exp(-(x / p[2])^p[1]))^p[3], tr = exp, start = c(5.3, 66.8, 1)),
  `Generalised gamma` = list(np = 3, cdf = function(x, p) pgamma((x / p[1])^p[3], p[2] / p[3]), tr = exp, start = c(66.8, 5.3, 5.3)))
untr <- function(f, p) if (identical(f$tr, exp)) log(p) else c(p[1], log(p[2]))
fit2 <- function(f) {                  # gamma young component + main component of family f
  nll <- function(th) {
    pi1 <- plogis(th[1]); pg <- exp(th[2:3]); pm <- f$tr(th[-(1:3)])
    pb <- pi1 * diff(pgamma(edges, pg[1], pg[2])) + (1 - pi1) * diff(f$cdf(edges, pm))
    if (any(!is.finite(pb)) || any(pb[nb > 0] <= 0)) return(1e10)
    -sum(nb[nb > 0] * log(pb[nb > 0]))
  }
  best <- NULL; set.seed(1)
  for (s in 1:12) {
    th0 <- c(qlogis(0.036), log(c(1.35, 0.057)), untr(f, f$start)) + if (s > 1) rnorm(3 + f$np, 0, 0.3) else 0
    o <- tryCatch(optim(th0, nll, control = list(maxit = 5000)), error = function(e) NULL)
    if (!is.null(o)) o <- tryCatch(optim(o$par, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12)), error = function(e) o)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  th <- best$par; pi1 <- plogis(th[1]); pg <- exp(th[2:3]); pm <- f$tr(th[-(1:3)])
  E <- n * (pi1 * diff(pgamma(edges, pg[1], pg[2])) + (1 - pi1) * diff(f$cdf(edges, pm)))
  r <- (nb - E) / sqrt(E); lo <- head(edges, -1)
  data.frame(ll = -best$value, p = 3 + f$np, X2 = sum(r^2), r_38 = r[lo == 38], r_53 = r[lo == 53],
             r_63 = r[lo == 63], r_83 = r[lo == 83], pi_young = pi1)
}
alt <- do.call(rbind, lapply(names(fam), function(nm) cbind(main = nm, fit2(fam[[nm]]))))
alt$BIC <- -2 * alt$ll + alt$p * log(n); alt$dBIC <- alt$BIC - alt$BIC[alt$main == "Weibull"]
alt <- alt[order(alt$BIC), ]
write.csv(alt, file.path(SUPP_DIR, "alt_main_families_grouped.csv"), row.names = FALSE)
print(alt, digits = 6, row.names = FALSE)

## ---------------- 4. sensitivity to admissibility thresholds ----------------
ms_file <- "EM_results_mixed/model_search.csv"
if (file.exists(ms_file)) {
  ms <- read.csv(ms_file)
  grid <- expand.grid(min_pi = c(0.005, 0.01, 0.02), min_sd = c(3, 4, 5, 6), min_hits = c(1, 2, 3, 5), shift = c(TRUE, FALSE))
  grid$selected <- NA_character_
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    ok <- ms$min_pi >= g$min_pi & ms$min_sd >= g$min_sd & ms$n_hit >= g$min_hits & ms$hess_pd
    if (g$shift) ok <- ok & (is.na(ms$shift_stable) | ms$shift_stable)
    grid$selected[i] <- if (any(ok)) ms$model[ok][which.min(ms$BIC[ok])] else "none"
  }
  write.csv(grid, file.path(SUPP_DIR, "threshold_sensitivity.csv"), row.names = FALSE)
  print(table(grid$shift, grid$selected))
} else cat("Skipping threshold sensitivity:", ms_file, "not found (run grouped_EM.R first).\n")

cat("Done. Results in", SUPP_DIR, "\n")
