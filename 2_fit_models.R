library(GAS)
library(KFAS)

load("results/series.RData")

# Score-driven (GAS) models
specGN <- UniGASSpec(Dist = "norm", ScalingType = "Identity",
                     GASPar = list(location = TRUE, scale = FALSE))
specSt <- UniGASSpec(Dist = "std", ScalingType = "Identity",
                     GASPar = list(location = TRUE, scale = FALSE, shape = FALSE))

set.seed(20260511)
fit_norm_5 <- UniGASFit(specGN, data=y5)
fit_std_5 <- UniGASFit(specSt, data=y5)
fit_norm_32 <- UniGASFit(specGN, data=y32)
fit_std_32 <- UniGASFit(specSt, data=y32)

#get loglik from fit object
get_loglik <- function(fit) as.numeric(fit@Estimates$IC["llk"])
get_aic <- function(fit) as.numeric(fit@Estimates$IC["AIC"])
get_bic <- function(fit) as.numeric(fit@Estimates$IC["BIC"])
get_npar <- function(fit) as.numeric(fit@Estimates$IC["np"])


# Parameter-driven (Kalman filter) model
build_ssm <- function(y,theta) {
  phi <- tanh(theta[1])
  sig_eps2 <- exp(theta[2])
  sig_eta2 <- exp(theta[3])
  P1 <- sig_eta2 / (1-phi^2)   #stationary initial variance
  
  SSModel(
    y ~ -1 + SSMcustom(
      Z = matrix(1, 1, 1), T = matrix(phi, 1, 1),
      R = matrix(1, 1, 1), Q = matrix(sig_eta2, 1, 1),
      a1 = matrix(0, 1, 1), P1 = matrix(P1, 1, 1),
      P1inf = matrix(0, 1, 1)
    ),
    H=matrix(sig_eps2, 1, 1)
  )
}

neg_loglik_ssm <- function(theta, y) -as.numeric(logLik(build_ssm(y, theta)))

fit_kf <- function(y, init = c(atanh(0.7), log(1.0), log(0.5))) {
  opt <- optim(par = init, fn = neg_loglik_ssm, y = y,
               method = "BFGS", control = list(reltol = 1e-10, maxit = 500),
               hessian = TRUE)
  phi <- tanh(opt$par[1])
  sig_eps2 <- exp(opt$par[2])
  sig_eta2 <- exp(opt$par[3])
  
  # filtered state and predictive variance from KFAS
  kfas_out <- KFS(build_ssm(y,opt$par), filtering="state", smoothing="none")
  mu_pred <- as.numeric(kfas_out$a[seq_len(length(y)), 1])
  P_pred  <- as.numeric(kfas_out$P[1, 1, seq_len(length(y))])
  
  loglik <- -opt$value
  list(phi = phi, sigma_eps2 = sig_eps2, sigma_eta2 = sig_eta2,
       loglik = loglik,
       AIC = -2*loglik + 2*3,
       BIC = -2*loglik + log(length(y))*3,
       n_par = 3,
       lambda = mu_pred,
       P = P_pred)
}

# estimated parameters of GAS
get_dyn <- function(fit) c(
  omega = as.numeric(fit@Estimates$lParList$vKappa["kappa1"]),
  phi = as.numeric(fit@Estimates$lParList$mB[1,1]),
  kappa = as.numeric(fit@Estimates$lParList$mA[1,1])
)

# GAS Gaussian ROI 5:
print(get_dyn(fit_norm_5)); print(fit_norm_5@Estimates$StaticFit$vTheta)
# GAS Student-t ROI 5:
print(get_dyn(fit_std_5)); print(fit_std_5@Estimates$StaticFit$vTheta)
# GAS Gaussian ROI 32:
print(get_dyn(fit_norm_32)); print(fit_norm_32@Estimates$StaticFit$vTheta)
# GAS Student-t ROI 32
print(get_dyn(fit_std_32)); print(fit_std_32@Estimates$StaticFit$vTheta)

# estimated parameters of KF
kf_5 <- fit_kf(y5)
kf_32 <- fit_kf(y32)
cat(sprintf("KF ROI 5: phi = %.4f, sigma_eps^2 = %.4f, sigma_eta^2 = %.4f, logL = %.3f\n",
            kf_5$phi, kf_5$sigma_eps2, kf_5$sigma_eta2, kf_5$loglik))
cat(sprintf("KF ROI 32: phi = %.4f, sigma_eps^2 = %.4f, sigma_eta^2 = %.4f, logL = %.3f\n",
            kf_32$phi, kf_32$sigma_eps2, kf_32$sigma_eta2, kf_32$loglik))


# Comparison table
row_gas <- function(fit, name) data.frame(model = name, logLik = get_loglik(fit),
                                          AIC = get_aic(fit), BIC = get_bic(fit), n_par = get_npar(fit))
row_kf <- function(fit, name) data.frame(model = name, logLik = fit$loglik,
                                          AIC = fit$AIC, BIC = fit$BIC, n_par = fit$n_par)

cmp_tab <- rbind(
  row_gas(fit_norm_5, "ROI 5 / GAS Gaussian"),
  row_gas(fit_std_5, "ROI 5 / GAS Student-t"),
  row_kf (kf_5, "ROI 5 / Kalman filter"),
  row_gas(fit_norm_32, "ROI 32 / GAS Gaussian"),
  row_gas(fit_std_32, "ROI 32 / GAS Student-t"),
  row_kf (kf_32, "ROI 32 / Kalman filter")
)
print(cmp_tab, row.names = FALSE)
write.csv(cmp_tab, "results/fit_comparison.csv", row.names = FALSE)

#likelihood-ratio test (GAS Gaussian vs GAS Student-t)
LR_5 <- 2 * (get_loglik(fit_std_5) - get_loglik(fit_norm_5))
LR_32 <- 2 * (get_loglik(fit_std_32) - get_loglik(fit_norm_32))
p_5 <- 0.5 * pchisq(LR_5, df = 1, lower.tail = FALSE)
p_32 <- 0.5 * pchisq(LR_32, df = 1, lower.tail = FALSE)

cat(sprintf("LR test ROI 5: LR = %.3f, p = %.4g\n", LR_5,  p_5))
cat(sprintf("LR test ROI 32: LR = %.3f, p = %.4g\n", LR_32, p_32))

#save
save(fit_norm_5, fit_std_5, fit_norm_32, fit_std_32, kf_5, kf_32, file = "results/fits.RData")
