# Shiny calculator for quantile regression sample size and power.

Launch a web-based calculator for
[`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md).
Users who are not familiar with R can define the covariate (as in
[`rqfun`](https://statapps.github.io/power.ctepd/reference/rqfun.md)),
the quantile, the effect sizes and the error distribution, or upload
residuals from a pilot study, and see the sample size or power update as
the inputs change. An online version of the app is available at
<https://statapps-qreg-samplesize.share.connect.posit.cloud/>.

## Usage

``` r
run.rq.app(...)
```

## Arguments

- ...:

  Further arguments passed to `runApp` in package shiny, for example
  `port` or `launch.browser`.

## Details

The left panel defines the covariate object, the middle panel the test
(power or sample size, significance level, quantile, error standard
deviation, delta for each covariate term, and the error distribution or
a residual file for kernel smoothing), and the right panel shows the
result. A residual file should be a plain text file with one column of
numbers. Package shiny must be installed.

## Value

Called for its side effect of running the app; returns when the app is
closed.

## References

Gong, Z. and Chen, B. E. (2026). Power and sample size for quantile
regression with homoscedastic and location-scale errors.
arXiv:2612.33825.
[doi:10.48550/arXiv.2612.33825](https://doi.org/10.48550/arXiv.2612.33825)

Gong, Z. (2016). Estimation of Sample Size and Power for Quantile
Regression. Master's report, Queen's University.

## See also

[`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md),
[`rqfun`](https://statapps.github.io/power.ctepd/reference/rqfun.md)

## Examples

``` r
if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
  run.rq.app()
}
```
