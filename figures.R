## =====================================================================
## figures.R
## Draws the three figures of the paper with base R graphics:
##   Figure 1  single-year age distribution     (needs age_counts.csv)
##   Figure 2  fitted G+W mixture and residuals  (needs EM_results_mixed/ from grouped_EM.R)
##   Figure 3  model selection in the simulation (needs simulation_results/ from simulation_study.R)
## Output: folder figures/ (PNG, 300 dpi). Figures that lack their inputs are skipped.
## =====================================================================

dir.create("figures", showWarnings = FALSE)
blue <- "#1f4e79"; grey <- "#9e9e9e"

## ---------------- Figure 1 ----------------
counts <- read.csv("age_counts.csv")
png("figures/figure1_age_counts.png", width = 7.2, height = 3.2, units = "in", res = 300, pointsize = 9)
par(mar = c(4, 4.2, 1, 1))
col <- ifelse(counts$age %% 5 == 0, blue, "#bdbdbd")
barplot(counts$n, names.arg = ifelse(counts$age %% 10 == 0, counts$age, NA), col = col, border = NA, space = 0.15,
        xlab = "Recorded age at diagnosis (completed years; 98 = 98 and above)", ylab = "Number of cases", las = 1)
legend("topleft", fill = c(blue, "#bdbdbd"), border = NA, bty = "n", legend = c("Age ending in 0 or 5", "Other ages"))
dev.off()

## ---------------- Figure 2 ----------------
if (file.exists("EM_results_mixed/estimates_GW.csv")) {
  est <- read.csv("EM_results_mixed/estimates_GW.csv"); v <- setNames(est$estimate, est$quantity)
  res <- read.csv("EM_results_mixed/residuals_GW.csv")
  lo <- as.numeric(sub("[-+].*$", "", res$bin)); hi <- c(lo[-1], 100)      # open bin 98+ drawn to 100
  dens <- res$observed / (sum(res$observed) * (hi - lo)); mid <- (lo + hi) / 2
  x <- seq(0.05, 100, length.out = 2000)
  fy <- v["C1G_pi"] * dgamma(x, v["C1G_shape"], v["C1G_rate"])
  fm <- (1 - v["C1G_pi"]) * dweibull(x, v["C2W_shape"], v["C2W_scale"])
  png("figures/figure2_application.png", width = 7.2, height = 2.9, units = "in", res = 300, pointsize = 9)
  par(mfrow = c(1, 2), mar = c(4, 4.2, 2, 1))
  plot(NA, xlim = c(0, 100), ylim = c(0, 0.046), xlab = "Age at diagnosis (years)", ylab = "Density", las = 1, main = "")
  rect(lo, 0, hi, dens, col = "#d9d9d9", border = "white")
  lines(x, fy + fm, col = blue, lwd = 2); lines(x, fm, col = "#6baed6", lwd = 1.2, lty = 2); lines(x, fy, col = "#d95f02", lwd = 1.5)
  legend("topleft", bty = "n", lwd = c(2, 1.2, 1.5, NA), lty = c(1, 2, 1, NA), pch = c(NA, NA, NA, 15), pt.cex = 1.6,
         col = c(blue, "#6baed6", "#d95f02", "#d9d9d9"), cex = 0.9,
         legend = c("Fitted mixture", sprintf("Weibull, main (%.1f%%)", 100 * (1 - v["C1G_pi"])), sprintf("Gamma, young (%.1f%%)", 100 * v["C1G_pi"]), "Observed"))
  mtext("a", side = 3, adj = -0.15, line = 0.5, font = 2)
  r <- res$pearson; cl <- ifelse(abs(r) > 2, blue, grey)
  plot(mid, r, type = "h", col = cl, lwd = 1.5, xlim = c(0, 100), xlab = "Age at diagnosis (years)", ylab = "Pearson residual", las = 1)
  points(mid, r, pch = 19, cex = 0.6, col = cl); abline(h = 0); abline(h = c(-2, 2), lty = 2, col = grey)
  mtext("b", side = 3, adj = -0.15, line = 0.5, font = 2)
  dev.off()
} else cat("Skipping Figure 2: run grouped_EM.R (BIN_SCHEME <- \"mixed\") first.\n")

## ---------------- Figure 3 ----------------
if (file.exists("simulation_results/sim_performance.csv")) {
  perf <- read.csv("simulation_results/sim_performance.csv")
  s <- perf[perf$estimand == "pi_young", ]
  meth <- c(M1_density = "M1 density", M2_single = "M2 one-year bins", M3_grouped = "M3 grouped (proposed)")
  cols <- c(M1_density = "#7f7f7f", M2_single = "#e08214", M3_grouped = blue); pchs <- c(15, 17, 19)
  whip <- c("0" = 100, "0.08" = 132, "0.15" = 160)
  png("figures/figure3_simulation_selection.png", width = 7.2, height = 2.8, units = "in", res = 300, pointsize = 9)
  par(mfrow = c(1, 3), mar = c(4, 4.2, 2.5, 0.5), oma = c(0, 0, 1.5, 0))
  for (k in seq_along(c(1000, 5000, 17548))) {
    nn <- c(1000, 5000, 17548)[k]
    plot(NA, xlim = c(90, 170), ylim = c(0, 80), xaxt = "n", las = 1, xlab = "Whipple index",
         ylab = if (k == 1) "Spurious third component (%)" else "")
    title(main = paste("n =", format(nn, big.mark = ",")), adj = 0, line = 0.8)
    axis(1, at = c(100, 132, 160))
    for (j in seq_along(meth)) {
      d <- s[s$n == nn & s$method == names(meth)[j], ]; d <- d[order(d$h), ]
      lines(whip[as.character(d$h)], 100 * d$sel_GWW, col = cols[j], lwd = 1.5, type = "o", pch = pchs[j])
    }
    mtext(letters[k], side = 3, adj = -0.15, line = 1, font = 2)
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  legend("top", horiz = TRUE, bty = "n", legend = meth, col = cols, pch = pchs, lwd = 1.5, cex = 0.95)
  dev.off()
} else cat("Skipping Figure 3: run simulation_study.R first.\n")

cat("Done. Figures in figures/\n")
