# rqfun object.

Create a rqfun object for power.rq.test.

## Usage

``` r
rqfun(mu=0, sd=1, dist='norm', term=c('1'), pos=2, method='exact', a=NA,  b=NA,
        B = 100000)
  # S3 method for class 'rqfun'
print(x, ...)
  # S3 method for class 'rqfun'
plot(x, beta = NULL, B = 100, ...)
```

## Arguments

- mu:

  Mean of independent variable under univariate case.

- sd:

  Standard deviation of independent variable under univariate case..

- dist:

  The distribution of the covariate: "norm" (normal), "unif" (uniform)
  or "bin" (binary, with `mu` the probability of 1).

- term:

  It takes a vector of strings of the form of integers or "log", "sqrt"
  and "exp" eg. term=c("1","-1","log", "sqrt") indicates there are 4
  variables: x,1/x,log(x) and sqrt(x)

- pos:

  The position of the regression coefficient(s) of interest (position of
  intercept is 1, but it is not important, so 1 is not recommended).

- method:

  "exact" or "sim" which are the methods to compute variance of
  regression coefficients, "exact" method is recommended when variables
  are chosen from x,x^2,x^3,...,and x^5

- a:

  If dist is "unif", this is the lower limit of uniform distribution. It
  is optional if "mu" and "sd" are already specified.

- b:

  If dist is "unif", this is the upper limit of uniform distribution. It
  is optional if "mu" and "sd" are already specified.

- B:

  Number of random draws of x used to approximate the matrix Q when
  `method = "sim"` (or when the exact method is not available). The
  simulation error of Q, and hence of the sample size, decreases with B,
  so use a large number (the default 100000 or more) in practice. Small
  values are only suitable for quick examples. In `plot`, the number of
  random values of x used to draw the curve.

- x:

  An object of class `rqfun`, for the `print` and `plot` methods.

- beta:

  Quantile regression coefficients used by `plot`, the intercept first;
  `NULL` sets all coefficients to 1.

- ...:

  Further arguments, not used.

## Details

A `rqfun` object has `print` and `plot` methods. Printing the object
(typing its name, or `print(x)`) lists the components of the covariate
vector X (the intercept followed by the terms of x), marks with `*` the
term(s) given by `pos` that are used in the sample size calculation, and
reports the distribution of x and the method (exact or simulation, with
the number of draws B) used to compute the matrix Q = E(X'X).
`plot(x, beta = NULL, B = 100)` draws the quantile regression function
g(x) = X'beta over B random values of x (at most 100 points are shown);
when `beta` is `NULL` all coefficients are set to 1.

## Value

`rqfun` returns an object of class 'rqfun', a list with elements

- mu:

  Mean of the independent variable

- sd:

  Standard deviation of the independent variable

- dist:

  Distribution of the independent variable

- term:

  Terms of x in the regression function

- pos:

  Position(s) of the coefficient(s) of interest

- method:

  Method used to compute the matrix Q

- B:

  Number of simulation draws used when Q is computed by simulation

- a, b:

  Limits of the uniform distribution (only when `dist = "unif"`)

`print.rqfun` prints a summary and returns `x` invisibly; `plot.rqfun`
plots the regression function and returns `NULL`.

## Examples

``` r
  #Construct x: log(x) and 1/sqrt(x) need x > 0, so use a uniform x on (1, 9).
  #The exact method only supports x, x^2 and x^3, so use simulation here.
  #(B = 10 only keeps the example fast; use B = 100000 or more in practice)
  x = rqfun(dist = "unif", a = 1, b = 9, pos = 2, term = c('1','log','1/sqrt'),
            method = 'sim', B = 10)

  ## sample size to detect the linear term with 80% power
  power.rq.test(x = x, power = 0.8, beta = c(1, 0.3, 0.5, 0.5))
#> 
#>      Sample size for quantile regression 
#> 
#>               n = 104395
#>            beta = 1.0, 0.3, 0.5, 0.5
#>             pos = 2
#>              sd = 1
#>       sig.level = 0.05
#>           power = 0.8000027
#>     alternative = two.sided
#> 
#> NOTE: Sample size based on  sim method
#> 
```
