library(tseries)
library(moments)

load("fMRI-ROI-time-series.RData")
dim(Y)

# extract the two candidate series
y5_full <- as.numeric(Y[5,,2,1]) # ROI 5 Gaussian candidate
y32_full <- as.numeric(Y[32,,2,1]) # ROI 32 non-Gaussian candidate

#drop NAs and align both series
na_idx <- unique(c(which(is.na(y5_full)), which(is.na(y32_full))))
keep_idx <- setdiff(seq_along(y5_full), na_idx)
y5 <- y5_full [keep_idx]
y32 <- y32_full[keep_idx]

# build a time index in seconds
TR_SEC <- 1.4
t_seconds <- (keep_idx-1) * TR_SEC

#save into results folder
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
save(y5, y32, t_seconds, TR_SEC, file = "results/series.RData")

# Descriptive stats and tests for one series
describe_series <- function(y,name) {
  jb <- jarque.bera.test(y)
  sw <- shapiro.test(y)
  adf <- suppressWarnings(adf.test(y, alternative = "stationary"))
  kpss <- suppressWarnings(kpss.test(y, null = "Level"))
  lb <- Box.test(y, lag = 20, type = "Ljung-Box")
  data.frame(
    series = name,
    n = length(y),
    mean = mean(y),
    skewness = skewness(y),
    ex_kurt = kurtosis(y)-3, 
    jb_p = jb$p.value,
    sw_p = sw$p.value,
    adf_p = adf$p.value,
    kpss_p = kpss$p.value,
    lb20_p = lb$p.value
  )
}

tab <- rbind(describe_series(y5, "ROI 5"), describe_series(y32, "ROI 32"))
print(round(tab[,-1], 4))
write.csv(tab, file = "results/eda_table.csv", row.names = FALSE)

# time-series plot
par(mfrow = c(2, 1), mar = c(4, 4, 3, 1), mgp = c(2.3, 0.8, 0))
plot(t_seconds, y5, type = "l", lwd = 0.7, col="navy", xlab="Time(s)", ylab="BOLD", main="ROI 5")
abline(h = mean(y5), col="grey50", lty = 2)
plot(t_seconds, y32, type = "l", lwd = 0.7, col="darkred", xlab="Time(s)", ylab="BOLD", main="ROI 32")
abline(h = mean(y32), col="grey50", lty = 2)

# fit a student-t distribution by mle
fit_t <- function(y) {
  nll <- function(par) {
    nu <- exp(par[1]) + 2
    mu <- par[2]
    sig <- exp(par[3])
    -sum(dt((y - mu) / sig, df = nu, log = TRUE) - log(sig))
  }
  o <- optim(c(log(5), mean(y), log(sd(y))), nll, method = "BFGS")
  c(df = exp(o$par[1]) + 2, mu = o$par[2], sigma = exp(o$par[3]))
}
tfit5 <- fit_t(y5)
tfit32 <- fit_t(y32)
tfit5
tfit32

# histograms
par(mfrow = c(2, 1), mar = c(4, 4, 3, 5), mgp = c(2.3, 0.8, 0))  # large right margin

hist(y5, breaks = 30, freq = FALSE, col="grey90", border="grey50", xlab="BOLD", main="ROI 5 - histogram")
xs <- seq(min(y5), max(y5), length.out = 500)
lines(xs, dnorm(xs, mean(y5), sd(y5)), col = "blue", lwd = 2)
lines(xs, dt((xs - tfit5["mu"]) / tfit5["sigma"], df = tfit5["df"]) / tfit5["sigma"], col="red", lwd=2, lty=2)
legend(x = max(y5)-2, y = par("usr")[4],
       c("Normal", sprintf("Student-t (nu = %.1f)", tfit5["df"])),
       col = c("blue", "red"), lty = c(1, 2), lwd = 2, bty = "n", cex = 0.85,
       xpd = TRUE)

hist(y32, breaks = 30, freq = FALSE, col="grey90", border="grey50", xlab="BOLD", main="ROI 32 - histogram")
xs <- seq(min(y32), max(y32), length.out = 500)
lines(xs, dnorm(xs, mean(y32), sd(y32)), col = "blue", lwd = 2)
lines(xs, dt((xs - tfit32["mu"]) / tfit32["sigma"], df = tfit32["df"]) / tfit32["sigma"], col="red", lwd=2, lty=2)
legend(x = max(y32)-2, y = par("usr")[4],
       c("Normal", sprintf("Student-t (nu = %.1f)", tfit32["df"])),
       col = c("blue", "red"), lty = c(1, 2), lwd = 2, bty = "n", cex = 0.85,
       xpd = TRUE)

# normal QQ plots
par(mfrow = c(2,1), mar = c(4, 4, 3, 1), mgp = c(2.3, 0.8, 0))
qqnorm(y5, main = "ROI 5 - Normal QQ", pch = 20, cex = 0.6); qqline(y5,col="red")
qqnorm(y32, main = "ROI 32 - Normal QQ", pch = 20, cex = 0.6); qqline(y32,col="red")

# ACF
par(mfrow = c(2,1), mar = c(4, 4, 3, 1), mgp = c(2.3, 0.8, 0))
acf(y5, lag.max = 30, main = "ROI 5 - ACF", col = "navy")
acf(y32, lag.max = 30, main = "ROI 32 - ACF", col = "darkred")

# PACF
par(mfrow = c(2,1), mar = c(4, 4, 3, 1), mgp = c(2.3, 0.8, 0))
pacf(y5, lag.max = 30, main = "ROI 5 - PACF", col = "navy")
pacf(y32, lag.max = 30, main = "ROI 32 - PACF", col = "darkred")
