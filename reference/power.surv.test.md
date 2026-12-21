# Power and sample size for survival distribution (One-sample)

Compute power and sample size of test or determine distribution of
alternative hypothesis to obtain target power (same as
power.anova.test).

## Usage

``` r
power.surv.test(n = NULL, sig.level = 0.05, s0 = NULL, s1 = NULL, 
                year = 3, accrual = 3, followup = 3, futile = NULL, 
                futile.prob = 0.01, power = NULL, 
                tol = .Machine$double.eps^0.25)
```

## Arguments

- n:

  Number of observations

- sig.level:

  Significance level (Type I error probability)

- year:

  Time point in which survival function is evaluated

- s0:

  Survival function at year = year under H0 (required, between 0 and 1)

- s1:

  Survival function at yaer = year under H1

- accrual:

  Years of accrual

- followup:

  Years of followup (minimum; see Value)

- power:

  Power of test (1 minus Type II error probability)

- futile:

  Optinal futility analysis, define the percentage of pearson-year for
  futility analysis. Value shall be between 0 and 1. Default is NULL.

- futile.prob:

  Significant level of futility analysis. Probability of rejecting the
  alternative hypothesis when H1 is true. Default is 0.01

- tol:

  tol for uniroot function

## Details

These calculations use Poisson process and person-year under
exponentioal distribution.

Exactly one of the parameters 'n','power' and 's1' must be passed as
NULL, and that parameter is determined from the others. Notice that the
last one has non-NULL default so NULL must be explicitly passed if you
want to compute it.

## Value

Object of class 'power.htest', a list of the arguments (including the
computed one) augmented with 'method' and 'note' elements.

- person.year:

  Total person-year of followup required for the final analysis

- pyear.per.pt:

  Expected person-years of followup per patient under H0 (accounting for
  deaths), so that person.year = n \* pyear.per.pt

- followup:

  Years of followup actually used. It can be slightly longer than the
  input followup, because followup is lengthened until the exact Poisson
  test has size sig.level

- crtl.event:

  Critical value for number of observed events to reject the null
  hypothesis H0

- crtl.survf:

  Critical value for observed survival function at year = year to reject
  the null hypothesis H0

- futile.pyear:

  Person-year for interim futility analysis

- futile.event:

  Reject H1 if observed event \> futile.event

- futile.prob:

  Probability of rejection H1 in the interim analysis when H1 is true

## References

Lawless, J. Statistical Models and Methods for Lifetime Data, John Wiley
and Sons, 1982 (equation 3.2.7 (page 108).

## Author

Bingshu E. Chen (bingshu.chen@queensu.ca)

## Note

'uniroot' is used to solve power equation for unknowns, so you may see
errors from it, notably about inability to bracket the root when invalid
arguments are given.

## See also

[`power.t.test`](https://rdrr.io/r/stats/power.t.test.html),
[`power.2surv.test`](https://statapps.github.io/power.ctepd/reference/power.2surv.test.md),
[`pwr.p.test`](https://rdrr.io/pkg/pwr/man/pwr.p.test.html)

## Examples

``` r
##
#pw = power.surv.test(n = 75, s0 = 0.83, s1 = 0.92, sig.level = 0.1)
#pw = power.surv.test(n = 75, s0 = 0.83, power = 0.8, followup = 3.08, sig.level = 0.1)

pw = power.surv.test(power = 0.8, s0 = 0.83, s1 = 0.92, followup = 3, sig.level = 0.1)
print(pw, digits = 4)
#> 
#>      One sample test for survival distribution 
#> 
#>               n = 49
#>              s0 = 0.83
#>              s1 = 0.92
#>     person.year = 209.2
#>    pyear.per.pt = 4.27
#>        followup = 3.485
#>      crtl.event = 8
#>      crtl.survf = 0.8916
#>       sig.level = 0.09999
#>           power = 0.8117
#>     alternative = greater
#> 
#> NOTE: Based on the assumption of Poisson Process
#> 
```
