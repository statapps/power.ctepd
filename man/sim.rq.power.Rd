\name{sim.rq.power}
\alias{sim.rq.power}

\title{
  Simulated power for quantile regression.
}
\description{
  Estimate the power of a test of quantile regression coefficients by Monte Carlo
  simulation. Data are generated from the same model that \code{\link{power.rq.test}}
  assumes, so the function can be used to check the asymptotic power and sample size
  from \code{power.rq.test} at a given \code{n}.
}
\usage{
  sim.rq.power(n, x, tau = 0.5, beta = 1, sd = 1, dist = "norm",
               sig.level = 0.05, nsim = 1000, se = "iid",
               alternative = c("two.sided", "one.sided"), gamma = NULL,
               rank.iid = is.null(gamma))
}
\arguments{
  \item{n}{Sample size of each simulated data set.}
  \item{x}{A \code{\link{rqfun}} object describing the covariate and the regression terms.}
  \item{tau}{The quantile between 0 and 1. The default is 0.5.}
  \item{beta}{Quantile regression coefficients, the intercept first and then one for each
    term of \code{x}.}
  \item{sd}{Standard deviation or scale of the error distribution, as in \code{\link{power.rq.test}}.}
  \item{dist}{The distribution of error: "norm", "cauchy", "gamma" (log-gamma error, as in
    \code{\link{power.rq.test}}), or a vector of residuals that are resampled.}
  \item{sig.level}{Significance level of the test. The default is 0.05.}
  \item{nsim}{Number of simulated data sets.}
  \item{se}{Method for the standard errors passed to \code{summary.rq} in package
    \pkg{quantreg}, for example "iid" (the assumption of \code{power.rq.test}),
    "nid" or "ker". Use \code{se = "rank"} for the rank-score test instead of a Wald test
    (see Details).}
  \item{alternative}{Choose either "one.sided" or "two.sided" test.}
  \item{gamma}{Coefficients of the scale function for location-scale errors, as in
    \code{\link{power.rq.test}}: \eqn{Y = X\beta + (X\gamma) e}. The default \code{NULL}
    means iid errors. With \code{gamma}, \code{se = "nid"} or \code{se = "rank"} is
    recommended.}
  \item{rank.iid}{Only for \code{se = "rank"}: use the iid form of the rank-score test
    (\code{TRUE}) or the form that allows heteroscedastic errors (\code{FALSE}). The default
    is \code{TRUE} for iid errors and \code{FALSE} when \code{gamma} is given.}
}
\details{
For each data set, the covariate is drawn from the distribution in \code{x},
\eqn{Y = X\beta + e} where the \eqn{\tau}-th quantile of \eqn{e} is 0, and the model is fitted
by \code{rq} in package \pkg{quantreg}. A single coefficient is tested by a t-test with
\eqn{n-p-1} degrees of freedom and several coefficients by a Wald F-test, the same tests that
\code{\link{power.rq.test}} uses. The one-sided test rejects for large positive values.
With \code{se = "rank"}, the coefficient(s) in \code{pos} are tested by the rank-score test
of Gutenbrunner et al. (1993), computed by \code{rq.test.rank} in package \pkg{quantreg} with
\code{score = "tau"}, as in \code{anova.rq(test = "rank")}. It needs no estimate of the
sparsity, has the same asymptotic power as the Wald test, so the sample size from
\code{\link{power.rq.test}} applies to it, and is two-sided only.
With \code{gamma}, the error of each subject is multiplied by \eqn{X\gamma}, which must be
positive, so \code{beta} remains the vector of \eqn{\tau}-th quantile coefficients; a normal
covariate is truncated to \eqn{\mu \pm 3} sd, as in \code{\link{power.rq.test}}.
Package \pkg{quantreg} must be installed.
}
\value{
  Object of class 'power.htest', a list with
  \item{n}{Sample size}
  \item{beta}{Quantile regression coefficients}
  \item{pos}{Position(s) of the coefficient(s) being tested}
  \item{tau}{Quantile}
  \item{sd}{Standard deviation or scale of the error distribution}
  \item{sig.level}{Significance level}
  \item{power}{Empirical power, the proportion of rejections}
  \item{power.se}{Monte Carlo standard error of the empirical power}
  \item{nsim}{Number of simulated data sets}
  \item{mean.estimate}{Mean of the estimated coefficient(s) being tested}
  \item{alternative}{One- or two-sided test}
}
\references{
Gong, Z. and Chen, B. E. (2026). Power and sample size for quantile regression with homoscedastic and location-scale errors. arXiv:2612.33825. \doi{10.48550/arXiv.2612.33825}

Gutenbrunner, C., Jureckova, J., Koenker, R. and Portnoy, S. (1993). Tests of linear
hypotheses based on regression rank scores. Journal of Nonparametric Statistics, 2, 307--331.

Koenker, R. (2005). Quantile Regression. Cambridge University Press.

Gong, Z. (2016). Estimation of Sample Size and Power for Quantile Regression.
Master's report, Queen's University.
}
\seealso{
  \code{\link{power.rq.test}}, \code{\link{rqfun}}
}
\examples{
x = rqfun(mu = 0.5, dist = "bin", pos = 2, term = c('1'))
pw = power.rq.test(x = x, power = 0.8, tau = 0.5, beta = c(0, 0.5), sd = 1)
pw
## check the asymptotic sample size by simulation
## (nsim = 3 only keeps the example fast; use nsim = 1000 or more in practice)
\donttest{
if (requireNamespace("quantreg", quietly = TRUE)) {
  set.seed(1)
  sim.rq.power(n = pw$n, x = x, tau = 0.5, beta = c(0, 0.5), sd = 1, nsim = 3)
  ## location-scale errors
  pg = power.rq.test(x = x, power = 0.8, tau = 0.75, beta = c(0, 0.5), sd = 1, gamma = c(1, 0.5))
  sim.rq.power(n = pg$n, x = x, tau = 0.75, beta = c(0, 0.5), sd = 1, nsim = 3,
               se = "nid", gamma = c(1, 0.5))
  ## rank-score test
  sim.rq.power(n = pw$n, x = x, tau = 0.5, beta = c(0, 0.5), sd = 1, nsim = 3, se = "rank")
}
}
}
