############################################################################################
#
# Simulation (Monte Carlo) power for quantile regression.
#
# Checks the asymptotic power of power.rq.test() by generating data from the same model,
#   Q_Y(tau | x) = X %*% beta,  Y = X %*% beta + e,  where the tau-th quantile of e is 0,
# fitting quantile regression (quantreg::rq) and counting rejections of H0: beta[pos] = 0.
# Error models follow Section 4.2 of Gong (2016): Normal, Cauchy, log-Gamma, or resampled
# residuals (kernel case).
#
############################################################################################
sim.rq.power = function(n, x, tau = 0.5, beta = 1, sd = 1, dist = "Norm",
                        sig.level = 0.05, nsim = 1000, se = "iid",
                        alternative = c("two.sided", "one.sided")) {
  if (!requireNamespace("quantreg", quietly = TRUE))
    stop("sim.rq.power needs the 'quantreg' package; install it with install.packages('quantreg').")
  if (!inherits(x, "rqfun"))
    stop("x must be an rqfun object.")
  alternative = match.arg(alternative)
  tside = switch(alternative, one.sided = 1, two.sided = 2)
  if (length(beta) != length(x$term) + 1)
    stop("beta must have length ", length(x$term) + 1, " (intercept and one per term).")

  pos = x$pos
  df  = length(pos)
  p   = length(x$term)

  # Error generator: tau-th quantile of every error distribution is 0.
  if (is.numeric(dist)) {
    res = dist - quantile(dist, tau, names = FALSE)
    rerr = function(n) sample(res, n, replace = TRUE)
  } else {
    rerr = switch(dist,
      Norm   = function(n) rnorm(n, 0, sd) - qnorm(tau, 0, sd),
      Cauchy = function(n) rcauchy(n, 0, sd) - qcauchy(tau, 0, sd),
      Gamma  = function(n) {
        k = 1/sd^2
        log(rgamma(n, k, scale = 1/k)) - log(qgamma(tau, k, scale = 1/k))
      },
      stop("dist must be 'Norm', 'Cauchy', 'Gamma' or a numeric vector of residuals."))
  }

  reject = logical(nsim)
  est = matrix(NA_real_, nsim, df)
  for (r in seq_len(nsim)) {
    X = .rqX(x, .rqXi(x, n))
    y = drop(X %*% beta) + rerr(n)
    # binary or discrete designs often give "nonunique solution" warnings
    fit = suppressWarnings(quantreg::rq(y ~ X - 1, tau = tau))
    sm = suppressWarnings(summary(fit, se = se, covariance = TRUE))
    b = fit$coefficients[pos]
    est[r, ] = b
    if (df == 1) {
      tstat = b/sqrt(sm$cov[pos, pos])
      crit = qt(1 - sig.level/tside, n - p - 1)
      reject[r] = if (tside == 1) tstat > crit else abs(tstat) > crit
    } else {
      W = as.numeric(t(b) %*% solve(sm$cov[pos, pos], b))/df
      reject[r] = W > qf(1 - sig.level, df, n - p - 1)
    }
  }
  power = mean(reject)

  structure(list(n = n, beta = beta, pos = pos, tau = tau, sd = sd,
                 sig.level = sig.level, power = power,
                 power.se = sqrt(power*(1 - power)/nsim), nsim = nsim,
                 mean.estimate = colMeans(est), alternative = alternative,
                 note = paste("Empirical power from", nsim, "simulated data sets; se =", se),
                 method = "Simulated power for quantile regression"),
            class = "power.htest")
}
