# Simulated power for quantile regression.

Estimate the power of a test of quantile regression coefficients by
Monte Carlo simulation. Data are generated from the same model that
[`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md)
assumes, so the function can be used to check the asymptotic power and
sample size from `power.rq.test` at a given `n`.

## Usage

``` r
sim.rq.power(n, x, tau = 0.5, beta = 1, sd = 1, dist = "norm",
               sig.level = 0.05, nsim = 1000, se = "iid",
               alternative = c("two.sided", "one.sided"), gamma = NULL,
               rank.iid = is.null(gamma))
```

## Arguments

- n:

  Sample size of each simulated data set.

- x:

  A [`rqfun`](https://statapps.github.io/power.ctepd/reference/rqfun.md)
  object describing the covariate and the regression terms.

- tau:

  The quantile between 0 and 1. The default is 0.5.

- beta:

  Quantile regression coefficients, the intercept first and then one for
  each term of `x`.

- sd:

  Standard deviation or scale of the error distribution, as in
  [`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md).

- dist:

  The distribution of error: "norm", "cauchy", "gamma" (log-gamma error,
  as in
  [`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md)),
  or a vector of residuals that are resampled.

- sig.level:

  Significance level of the test. The default is 0.05.

- nsim:

  Number of simulated data sets.

- se:

  Method for the standard errors passed to `summary.rq` in package
  quantreg, for example "iid" (the assumption of `power.rq.test`), "nid"
  or "ker". Use `se = "rank"` for the rank-score test instead of a Wald
  test (see Details).

- alternative:

  Choose either "one.sided" or "two.sided" test.

- gamma:

  Coefficients of the scale function for location-scale errors, as in
  [`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md):
  \\Y = X\beta + (X\gamma) e\\. The default `NULL` means iid errors.
  With `gamma`, `se = "nid"` or `se = "rank"` is recommended.

- rank.iid:

  Only for `se = "rank"`: use the iid form of the rank-score test
  (`TRUE`) or the form that allows heteroscedastic errors (`FALSE`). The
  default is `TRUE` for iid errors and `FALSE` when `gamma` is given.

## Details

For each data set, the covariate is drawn from the distribution in `x`,
\\Y = X\beta + e\\ where the \\\tau\\-th quantile of \\e\\ is 0, and the
model is fitted by `rq` in package quantreg. A single coefficient is
tested by a t-test with \\n-p-1\\ degrees of freedom and several
coefficients by a Wald F-test, the same tests that
[`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md)
uses. The one-sided test rejects for large positive values. With
`se = "rank"`, the coefficient(s) in `pos` are tested by the rank-score
test of Gutenbrunner et al. (1993), computed by `rq.test.rank` in
package quantreg with `score = "tau"`, as in `anova.rq(test = "rank")`.
It needs no estimate of the sparsity, has the same asymptotic power as
the Wald test, so the sample size from
[`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md)
applies to it, and is two-sided only. With `gamma`, the error of each
subject is multiplied by \\X\gamma\\, which must be positive, so `beta`
remains the vector of \\\tau\\-th quantile coefficients; a normal
covariate is truncated to \\\mu \pm 3\\ sd, as in
[`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md).
Package quantreg must be installed.

## Value

Object of class 'power.htest', a list with

- n:

  Sample size

- beta:

  Quantile regression coefficients

- pos:

  Position(s) of the coefficient(s) being tested

- tau:

  Quantile

- sd:

  Standard deviation or scale of the error distribution

- sig.level:

  Significance level

- power:

  Empirical power, the proportion of rejections

- power.se:

  Monte Carlo standard error of the empirical power

- nsim:

  Number of simulated data sets

- mean.estimate:

  Mean of the estimated coefficient(s) being tested

- alternative:

  One- or two-sided test

## References

Gong, Z. and Chen, B. E. (2026). Power and sample size for quantile
regression with homoscedastic and location-scale errors.
arXiv:2612.33825.
[doi:10.48550/arXiv.2612.33825](https://doi.org/10.48550/arXiv.2612.33825)

Gutenbrunner, C., Jureckova, J., Koenker, R. and Portnoy, S. (1993).
Tests of linear hypotheses based on regression rank scores. Journal of
Nonparametric Statistics, 2, 307–331.

Koenker, R. (2005). Quantile Regression. Cambridge University Press.

Gong, Z. (2016). Estimation of Sample Size and Power for Quantile
Regression. Master's report, Queen's University.

## See also

[`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md),
[`rqfun`](https://statapps.github.io/power.ctepd/reference/rqfun.md)

## Examples

``` r
x = rqfun(mu = 0.5, dist = "bin", pos = 2, term = c('1'))
pw = power.rq.test(x = x, power = 0.8, tau = 0.5, beta = c(0, 0.5), sd = 1)
pw
#> 
#>      Sample size for quantile regression 
#> 
#>               n = 200
#>            beta = 0.0, 0.5
#>             pos = 2
#>              sd = 1
#>       sig.level = 0.05
#>           power = 0.8015794
#>     alternative = two.sided
#> 
#> NOTE: Sample size based on  exact method
#> 
## check the asymptotic sample size by simulation
## (nsim = 3 only keeps the example fast; use nsim = 1000 or more in practice)
# \donttest{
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
#> 
#>      Simulated power for quantile regression 
#> 
#>               n = 200
#>            beta = 0.0, 0.5
#>             pos = 2
#>             tau = 0.5
#>              sd = 1
#>       sig.level = 0.05
#>           power = 1
#>        power.se = 0
#>            nsim = 3
#>   mean.estimate = 0.6288204
#>     alternative = two.sided
#> 
#> NOTE: Empirical power from 3 simulated data sets; rank-score test (iid = TRUE)
#> 
# }
```
