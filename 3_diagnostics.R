library(GAS)

load("results/series.RData")
load("results/fits.RData")

# filtered location mu_t from each fit
get_mu <- function(fit, T) as.numeric(fit@GASDyn$mTheta[1, seq_len(T)])
get_static <- function(fit, name) as.numeric(fit@Estimates$StaticFit$vTheta[name])

T5 <- length(y5)
T32 <- length(y32)

mu_norm_5 <- get_mu(fit_norm_5, T5)
mu_std_5 <- get_mu(fit_std_5, T5)
mu_kf_5 <- kf_5$lambda
mu_norm_32 <- get_mu(fit_norm_32, T32)
mu_std_32 <- get_mu(fit_std_32, T32)
mu_kf_32 <- kf_32$lambda

res_norm_5 <- y5 - mu_norm_5
res_std_5 <- y5 - mu_std_5
res_kf_5 <- y5 - mu_kf_5
res_norm_32 <- y32 - mu_norm_32
res_std_32 <- y32 - mu_std_32
res_kf_32 <- y32 - mu_kf_32

# filtered paths: observed series with all three filters overlaid
par(mfrow = c(2, 1), mar = c(4, 4, 2.5, 8), mgp = c(2.3, 0.8, 0))

plot(t_seconds, y5, type = "l", col = "grey60", lwd = 0.6, xlab = "Time(s)", ylab = "BOLD", main = "ROI 5 observed vs filters")
lines(t_seconds, mu_kf_5, col = "darkgreen", lwd = 1.5, lty = 4)
lines(t_seconds, mu_norm_5, col = "blue", lwd = 1.5)
lines(t_seconds, mu_std_5, col = "red", lwd = 1.5, lty = 2)
legend(x = max(t_seconds)+15, y = par("usr")[4],
       c("y_t", "Kalman", "SDM Gaussian", "SDM Student-t"),
       col = c("grey60", "darkgreen", "blue", "red"),
       lty = c(1, 4, 1, 2), lwd = c(0.6, 1.5, 1.5, 1.5), bty = "n", cex = 0.8, xpd = TRUE)

plot(t_seconds, y32, type = "l", col = "grey60", lwd = 0.6,
     xlab = "Time(s)", ylab = "BOLD", main = "ROI 32 observed vs filters")
lines(t_seconds, mu_kf_32, col = "darkgreen", lwd = 1.5, lty = 4)
lines(t_seconds, mu_norm_32, col = "blue", lwd = 1.5)
lines(t_seconds, mu_std_32, col = "red", lwd = 1.5, lty = 2)
legend(x = max(t_seconds)+15, y = par("usr")[4],
       c("y_t", "Kalman", "SDM Gaussian", "SDM Student-t"),
       col = c("grey60", "darkgreen", "blue", "red"),
       lty = c(1, 4, 1, 2), lwd = c(0.6, 1.5, 1.5, 1.5), bty = "n", cex = 0.8, xpd = TRUE)

# zoom on the largest outlier in ROI 32 (where the filters disagree)
outlier_idx <- which.max(abs(y32 - mean(y32)))
zoom <- max(1, outlier_idx - 15):min(T32, outlier_idx + 20)

par(mar = c(4, 4, 2.5, 8), mgp = c(2.3, 0.8, 0))
plot(t_seconds[zoom], y32[zoom], type = "b", pch = 20, cex = 0.6, col = "grey50",
     xlab = "Time(s)", ylab = "BOLD",
     main = "ROI 32 outlier region")
lines(t_seconds[zoom], mu_kf_32  [zoom], col = "darkgreen", lwd = 2, lty = 4)
lines(t_seconds[zoom], mu_norm_32[zoom], col = "blue", lwd = 2)
lines(t_seconds[zoom], mu_std_32 [zoom], col = "red", lwd = 2, lty = 2)
abline(v = t_seconds[outlier_idx], col = "grey", lty = 3)
legend(x = max(t_seconds[zoom])+1.5, y = par("usr")[4],
       c("y_t", "Kalman", "SDM Gaussian", "SDM Student-t"),
       col = c("grey50", "darkgreen", "blue", "red"),
       lty = c(1, 4, 1, 2), pch = c(20, NA, NA, NA),
       lwd = c(NA, 2, 2, 2), bty = "n", cex = 0.85, xpd = TRUE)

# Ljung-Box on residuals (lags 5, 10, 20)
lb <- function(r) sapply(c(5, 10, 20), function(L) Box.test(r, lag = L, type = "Ljung-Box")$p.value)
lb_tab <- rbind(
  "ROI 5 / KF" = lb(res_kf_5),
  "ROI 5 / SDM Gaussian" = lb(res_norm_5),
  "ROI 5 / SDM Student-t" = lb(res_std_5),
  "ROI 32 / KF" = lb(res_kf_32),
  "ROI 32 / SDM Gaussian" = lb(res_norm_32),
  "ROI 32 / SDM Student-t" = lb(res_std_32)
)
colnames(lb_tab) <- c("lag5", "lag10", "lag20")
round(lb_tab, 4)

# PIT (probability integral transform): if conditional distribution is correctly specified,
# z_t = F_t(y_t) ~ Uniform(0,1). U-shape signals heavy tails the model misses.
pit_norm <- function(y, mu, s) pnorm(y, mu, s)
pit_std <- function(y, mu, s, nu) pt((y - mu) / s, df = nu)

z_kf_5    <- pit_norm(y5,  mu_kf_5,    sqrt(kf_5$P  + kf_5$sigma_eps2))
z_norm_5  <- pit_norm(y5,  mu_norm_5,  sd(res_norm_5))
z_kf_32   <- pit_norm(y32, mu_kf_32,   sqrt(kf_32$P + kf_32$sigma_eps2))
z_norm_32 <- pit_norm(y32, mu_norm_32, sd(res_norm_32))

# For Student-t: the third arg of pit_std is the scale sigma in the t density.
# SD = sigma * sqrt(nu/(nu-2)), so sigma = SD / sqrt(nu/(nu-2)) = SD * sqrt((nu-2)/nu)
nu5  <- get_static(fit_std_5,  "shape")
nu32 <- get_static(fit_std_32, "shape")
z_std_5  <- pit_std(y5,  mu_std_5,  sd(res_std_5)  * sqrt((nu5  - 2)/nu5),  nu5)
z_std_32 <- pit_std(y32, mu_std_32, sd(res_std_32) * sqrt((nu32 - 2)/nu32), nu32)

plot_pit <- function(z,ttl) {
  hist(z, breaks = 20, freq = FALSE, col = "grey90", border = "grey50",
       xlab = "PIT z_t", main = ttl, xlim = c(0, 1))
  abline(h = 1, col = "red", lwd = 2, lty = 2)
}

par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1), mgp = c(2.3, 0.8, 0))
plot_pit(z_kf_5, "ROI 5 / KF")
plot_pit(z_norm_5, "ROI 5 / SDM Gaussian")
plot_pit(z_std_5, "ROI 5 / SDM Student-t")
plot_pit(z_kf_32, "ROI 32 / KF")
plot_pit(z_norm_32, "ROI 32 / SDM Gaussian")
plot_pit(z_std_32, "ROI 32 / SDM Student-t")
