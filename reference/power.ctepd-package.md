# Power and Sample Size for Clinical Trials and Epidemiology

This package provides a set of tools for power and sample size
calculations in clinical trials and epidemiology.

## Details

"power.ctepd" is an R package for power and sample size calculations in
clinical trials and epidemiology. Please use the following steps to
install 'power.ctepd' package:

1\. First, you need to install the 'devtools' package. You can skip this
step if you have 'devtools' installed in your R. Invoke R and then type

install.packages("devtools")

2\. Load the devtools package.

library(devtools)

3\. Install "power.ctepd" package with R command

install_github("statapps/power.ctepd")

Main functions:

- [`power.surv.test`](https://statapps.github.io/power.ctepd/reference/power.surv.test.md),
  [`power.2surv.test`](https://statapps.github.io/power.ctepd/reference/power.2surv.test.md):
  one- and two-sample tests for survival data.

- [`conditional.power`](https://statapps.github.io/power.ctepd/reference/conditional.power.md):
  conditional power for group sequential trials.

- [`n.pick.winner`](https://statapps.github.io/power.ctepd/reference/n.pick.winner.md):
  pick-the-winner design for randomized phase II trials.

- [`power.pga.snp`](https://statapps.github.io/power.ctepd/reference/power.pga.md),
  [`power.pga.hap`](https://statapps.github.io/power.ctepd/reference/power.pga.md):
  case-control genetic association studies.

- [`power.fdr.tt`](https://statapps.github.io/power.ctepd/reference/power.fdr.tt.md):
  two-sample t-tests controlling the false discovery rate.

- [`power.rq.test`](https://statapps.github.io/power.ctepd/reference/power.rq.test.md):
  quantile regression.

- [`smr.ca`](https://statapps.github.io/power.ctepd/reference/smr.ca.md):
  standardized mortality ratio using Canadian life tables.

## Author

Bingshu E. Chen

Maintainer: Bingshu E. Chen \<bingshu.chen@queensu.ca\>

## References

Simon, R., Wittes, R. E. and Ellenberg, S. S. (1985). Randomized phase
II clinical trials. Cancer Treatment Reports, 69, 1375-1381.

Lawless, J. F. (1982). Statistical Models and Methods for Lifetime Data.
John Wiley and Sons.

Koenker, R. (2005). Quantile Regression. Cambridge University Press.

## See also

`power.t.test, ` `pwr.p.test, ` `pwr.2p.test`

## Examples

``` r
pw = power.surv.test(n = 75, s0 = 0.83, s1 = 0.92, sig.level = 0.1)
```
