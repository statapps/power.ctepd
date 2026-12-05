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
sim.rq.power = function(n, x, tau = 0.5, beta = 1, sd = 1, dist = "norm",
                        sig.level = 0.05, nsim = 1000, se = "iid",
                        alternative = c("two.sided", "one.sided"), gamma = NULL,
                        rank.iid = is.null(gamma)) {
  if (!requireNamespace("quantreg", quietly = TRUE))
    stop("sim.rq.power needs the 'quantreg' package; install it with install.packages('quantreg').")
  if (!inherits(x, "rqfun"))
    stop("x must be an rqfun object.")
  alternative = match.arg(alternative)
  tside = switch(alternative, one.sided = 1, two.sided = 2)
  rank = identical(se, "rank")
  if (rank && tside == 1)
    stop("The rank-score test is two-sided; use alternative = 'two.sided' with se = 'rank'.")
  if (length(beta) != length(x$term) + 1)
    stop("beta must have length ", length(x$term) + 1, " (intercept and one per term).")

  if (!is.null(gamma) && length(gamma) != length(x$term) + 1)
    stop("gamma must have length ", length(x$term) + 1, " (intercept and one per term).")

  pos = x$pos
  df  = length(pos)
  p   = length(x$term)

  # Error generator: tau-th quantile of every error distribution is 0.
  if (is.numeric(dist)) {
    res = dist - quantile(dist, tau, names = FALSE)
    rerr = function(n) sample(res, n, replace = TRUE)
  } else {
    rerr = switch(dist,
      norm   = function(n) rnorm(n, 0, sd) - qnorm(tau, 0, sd),
      cauchy = function(n) rcauchy(n, 0, sd) - qcauchy(tau, 0, sd),
      gamma  = function(n) {
        k = 1/sd^2
        log(rgamma(n, k, scale = 1/k)) - log(qgamma(tau, k, scale = 1/k))
      },
      stop("dist must be 'norm', 'cauchy', 'gamma' or a numeric vector of residuals."))
  }

  reject = logical(nsim)
  est = matrix(NA_real_, nsim, df)
  for (r in seq_len(nsim)) {
    xi = .rqXi(x, n)
    if (!is.null(gamma) && x$dist == 'norm') {
      # truncate a normal x to mu +/- 3 sd, as in power.rq.test
      out = abs(xi - x$mu) > 3*x$sd
      while (any(out)) {
        xi[out] = .rqXi(x, sum(out))
        out = abs(xi - x$mu) > 3*x$sd
      }
    }
    X = .rqX(x, xi)
    if (is.null(gamma)) {
      y = drop(X %*% beta) + rerr(n)
    } else {
      # location-scale errors: Y = X'beta + (X'gamma) e, tau-th quantile of Y is X'beta
      h = drop(X %*% gamma)
      if (any(h <= 0))
        stop("The scale X'gamma must be positive for every covariate value; change gamma.")
      y = drop(X %*% beta) + h*rerr(n)
    }
    # binary or discrete designs often give "nonunique solution" warnings
    fit = suppressWarnings(quantreg::rq(y ~ X - 1, tau = tau))
    b = fit$coefficients[pos]
    est[r, ] = b
    if (rank) {
      # rank-score test of H0: beta[pos] = 0 (Gutenbrunner et al. 1993), as in
      # anova.rq(test = "rank"); no estimate of the sparsity is needed
      pv = suppressWarnings(quantreg::rq.test.rank(X[, -pos, drop = FALSE], X[, pos, drop = FALSE],
                                                   y, tau = tau, score = "tau", iid = rank.iid)$pvalue)
      reject[r] = pv < sig.level
      next
    }
    sm = suppressWarnings(summary(fit, se = se, covariance = TRUE))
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
                 note = paste0("Empirical power from ", nsim, " simulated data sets; ",
                               if (rank) paste0("rank-score test (iid = ", rank.iid, ")") else paste0("se = ", se),
                               if (!is.null(gamma)) paste0("; location-scale errors, gamma = (",
                                                           paste(gamma, collapse = ", "), ")")),
                 method = "Simulated power for quantile regression"),
            class = "power.htest")
}
