# Power and sample size for quantile regression.

Compute power and sample size of test under alternative hypothesis to
obtain target power (same as power.anova.test)

## Usage

``` r
power.rq.test(n=NULL, x=NULL, sig.level=0.05,power=NULL, tau = 0.5,
                     beta=1, sd=1, dist="norm", kernel.smooth="norm", bw=NULL,
                     alternative = c("two.sided", "one.sided"), rho = 0, gamma = NULL,
                     sparsity = c("kernel", "diffquot"), conf = NULL, B.boot = 1000)
```

## Arguments

- n:

  Given sample size to compute power.

- x:

  A [`rqfun`](https://statapps.github.io/power.ctepd/reference/rqfun.md)
  object.See "Details" and "Examples".

- sig.level:

  Significance level of the test. The default is 0.05.

- power:

  Power of the test between 0 and 1. It is required to compute sample
  size.

- tau:

  The desired quantile between 0 and 1. The default is 0.5.

- beta:

  The desired quantile regression coefficient. It can be a sigle number
  or a vector.

- sd:

  Standard deviation or scale of error distribution.

- dist:

  The distribution of error: "norm" (normal), "cauchy", "gamma" (a gamma
  error on the log scale), or a vector of residuals if the distribution
  is unknown and to be estimated.

- kernel.smooth:

  The kernel used to smooth the residuals: "norm" (standard normal, the
  default), or B-spline kernels of increasing order "unif" (uniform on
  -1/2 to 1/2), "tri" (triangular), "quad" (quadratic) and "cubic".

- bw:

  The bandwidth used in kernel smoothing. Small bandwidth results in
  under-smoothing whereas large bandwidth causes over-smoothing. The
  default NULL uses Silverman's (1986) rule of thumb, \\0.9\min(s,
  IQR/1.34)m^{-1/5}\\ for \\m\\ residuals with standard deviation \\s\\
  ([`bw.nrd0`](https://rdrr.io/r/stats/bandwidth.html)), which is robust
  to heavy tails.

- alternative:

  Choose either "one.sided" for one sided test or "two.sided" for two
  sided test.

- rho:

  Correlation between the covariate of interest and other covariates
  that the analysis will adjust for but that are not in `x`; with
  several adjustment covariates, the multiple correlation (the square
  root of \\R^2\\ from regressing the covariate of interest on them).
  The variance of the tested coefficient(s) is inflated by
  \\1/(1-\rho^2)\\. The default 0 means no adjustment covariates.

- gamma:

  Coefficients of the scale function for location-scale errors, \\Y =
  X'\beta + (X'\gamma)\epsilon\\, one for the intercept and one for each
  term of `x`. The error \\\epsilon\\ has the distribution given by
  `dist` and `sd`. The default `NULL` means iid errors. To make `sd` the
  error scale at the covariate mean \\\mu\\, use
  `gamma = c(1 - g1*mu, g1)`.

- sparsity:

  How the sparsity \\s(\tau) = 1/f\\F^{-1}(\tau)\\\\ is estimated when
  `dist` is a vector of residuals: `"kernel"` (the default) uses kernel
  smoothing with `kernel.smooth` and `bw`; `"diffquot"` uses the
  difference quotient \\\\\hat Q(\tau+h)-\hat Q(\tau-h)\\/(2h)\\ of the
  sample quantiles with the Hall-Sheather (1988) bandwidth \\h\\, as in
  the `"nid"` standard errors of quantreg.

- conf:

  When `dist` is a vector of residuals: if given, for example
  `conf = 0.8`, the sample size is based on the bootstrap upper `conf`
  confidence limit of the sparsity, a conservative choice for a small
  pilot study. The default `NULL` uses the point estimate.

- B.boot:

  Number of bootstrap resamples of the residuals when `conf` is given.

## Details

The name `power.rq.test` follows the function
[`rq`](https://rdrr.io/pkg/quantreg/man/rq.html) for quantile regression
in package quantreg (Koenker, 2005): the sample size and power are for a
test of coefficients in a model that would be fitted by `rq()`.

A [`rqfun`](https://statapps.github.io/power.ctepd/reference/rqfun.md)
object needs to be defined in univariate regression situation. Here
"univariate" means the independent variables are transformation of a
single variable. It is defined as following: x = rqfun(mu=0, sd=1,
dist='norm', term=c('1'), pos=2, method='exact', a =NA, b=NA). It
contains the information of the independent variable.

Adjustment covariates, such as confounders, are handled through `rho`:
under iid errors, adding covariates with multiple correlation \\\rho\\
with the covariate of interest multiplies its asymptotic variance, and
so the sample size, by the variance inflation factor \\1/(1-\rho^2)\\,
as in linear regression. Their own coefficients do not affect the sample
size.

Under location-scale errors (`gamma` given), the slopes \\\beta(\tau)\\
change with \\\tau\\ and the variance is the sandwich
\\\tau(1-\tau)s(\tau)^2 D_1^{-1} D_0 D_1^{-1}\\, where \\s(\tau)\\ is
the sparsity of \\\epsilon\\, \\D_0 = E(XX')\\ and \\D_1 =
E(XX'/X'\gamma)\\ (Koenker, 2005, Section 4.2). \\D_0\\ and \\D_1\\ are
exact for a binary covariate and otherwise computed from `B` random
draws of the covariate (see
[`rqfun`](https://statapps.github.io/power.ctepd/reference/rqfun.md)). A
normal covariate is truncated to \\\mu \pm 3\\ sd, so that \\X'\gamma\\
can be positive on its support; \\X'\gamma\\ must be positive for every
covariate value.

Without `gamma`, it is assumed that error distribution is iid, so the
calculation of variance of regression coefficients are based on Section
3.2.2 of Quantile Regression(2005).

## Value

Object of class 'power.htest', a list of the arguments (including the
computed one) augmented with 'method' and 'note' elements.

- n:

  Sample size (computed when `power` is given, rounded up)

- beta:

  Quantile regression coefficients

- pos:

  Position(s) of the coefficient(s) being tested

- sd:

  Standard deviation or scale of the error distribution

- sig.level:

  Significance level

- power:

  Power of the test at `n`

- alternative:

  One- or two-sided test

## Note

Either n or power needs to be defined. They can not be NULL at the same
time. If estimated sample size is desired, power should be given; if
estimated power is desired, actual sample size n should be given.

## References

Gong, Z. and Chen, B. E. (2026). Power and sample size for quantile
regression with homoscedastic and location-scale errors.
arXiv:2612.33825.
[doi:10.48550/arXiv.2612.33825](https://doi.org/10.48550/arXiv.2612.33825)

Roger Koenker. (2005)Quantile Regression. Cambridge University Press.
Hall, P. and Sheather, S.J. (1988). On the distribution of a studentized
quantile. Journal of the Royal Statistical Society, Series B, 50,
381-391.

Silverman, B.W. (1986). Density Estimation for Statistics and Data
Analysis. London: Chapman & Hall/CRC.

## Examples

``` r
 #Construct x
 x = rqfun(mu = 5, sd = 1.5, dist = "norm", pos = 2, term = c('1'),a=NA,b=NA, method = 'exact')
 #Compute estimated sample size when power is 0.8
 power.rq.test(x=x, power = 0.8, tau = 0.2, beta = c(1,0.5),
                sd = 10, dist = "norm", alternative = 'two.sided')
#> 
#>      Sample size for quantile regression 
#> 
#>               n = 2851
#>            beta = 1.0, 0.5
#>             pos = 2
#>              sd = 10
#>       sig.level = 0.05
#>           power = 0.8000877
#>     alternative = two.sided
#> 
#> NOTE: Sample size based on  exact method
#> 
 #Binary exposure (47% exposed), adjusted for a confounder with correlation 0.3
 xb = rqfun(mu = 0.47, dist = "bin", pos = 2, term = c('1'))
 power.rq.test(x = xb, power = 0.8, tau = 0.5, beta = c(0, 0.5), sd = 1)
#> 
#>      Sample size for quantile regression 
#> 
#>               n = 200
#>            beta = 0.0, 0.5
#>             pos = 2
#>              sd = 1
#>       sig.level = 0.05
#>           power = 0.8001672
#>     alternative = two.sided
#> 
#> NOTE: Sample size based on  exact method
#> 
 power.rq.test(x = xb, power = 0.8, tau = 0.5, beta = c(0, 0.5), sd = 1, rho = 0.3)
#> 
#>      Sample size for quantile regression 
#> 
#>               n = 220
#>            beta = 0.0, 0.5
#>             pos = 2
#>              sd = 1
#>       sig.level = 0.05
#>           power = 0.8009104
#>     alternative = two.sided
#> 
#> NOTE: Sample size based on  exact method; adjusted for covariates with rho = 0.3
#> 
 #Location-scale errors: the error scale is 1 if unexposed and 1.5 if exposed
 power.rq.test(x = xb, power = 0.8, tau = 0.75, beta = c(0, 0.5), sd = 1, gamma = c(1, 0.5))
#> 
#>      Sample size for quantile regression 
#> 
#>               n = 391
#>            beta = 0.0, 0.5
#>             pos = 2
#>              sd = 1
#>       sig.level = 0.05
#>           power = 0.8000132
#>     alternative = two.sided
#> 
#> NOTE: Sample size based on  exact method; location-scale errors, gamma = (1, 0.5)
#> 
 #Sparsity from 100 pilot residuals: difference quotient, and a bootstrap upper 80% limit
 e = rnorm(100)
 power.rq.test(x = xb, power = 0.8, tau = 0.5, beta = c(0, 0.5), dist = e, sparsity = "diffquot")
#> 
#>      Sample size for quantile regression 
#> 
#>               n = 127
#>            beta = 0.0, 0.5
#>             pos = 2
#>              sd = 1
#>       sig.level = 0.05
#>           power = 0.8025631
#>     alternative = two.sided
#> 
#> NOTE: Sample size based on  exact method; sparsity from residuals (diffquot)
#> 
 power.rq.test(x = xb, power = 0.8, tau = 0.5, beta = c(0, 0.5), dist = e, conf = 0.8, B.boot = 10)
#> 
#>      Sample size for quantile regression 
#> 
#>               n = 174
#>            beta = 0.0, 0.5
#>             pos = 2
#>              sd = 1
#>       sig.level = 0.05
#>           power = 0.8001039
#>     alternative = two.sided
#> 
#> NOTE: Sample size based on  exact method; sparsity from residuals (kernel, bootstrap upper 0.8 limit)
#> 
 
```
