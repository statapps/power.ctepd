# Conditional power for sequential tests.

Compute conditional power for Sequential tests in clinical trials.

## Usage

``` r
conditional.power(tk=0, theta=-0.5, sig.level=0.025, power = 0.8, tm = 0.5)

# Conditional power for survival analysis
#
  cpower.surv(hrk = 1.0, HR = 0.7, sig.level = 0.025, power = 0.8, tm = 0.5) 
#
#
# Conditional power for t-test
#
  cpower.tt(muk = 0.0, mu = 0.7, sig.level = 0.025, power = 0.8, 
      tm = 0.5, sigma = 1.0, cc.ratio = 1) 
#
#
```

## Arguments

- cc.ratio:

  Control / case ratio, default is 1

- sig.level:

  Significance level (Type I error probability)

- power:

  Power of test (1 minus Type II error probability)

- HR:

  Target hazards ratio for survival outcome

- mu:

  Target difference for continuous outcome

- sigma:

  Standard error for continuous outcome

- theta:

  Difference under althernative hypothesis

- muk:

  Difference in mean for the k^th interim analysis

- tk:

  Test statistics Tk for the k^th interim analysis

- hrk:

  Observed harzards ratio for the k^th interim analysis

- tm:

  Time of the k^th test (percentage of information)

## Details

Calculate conditional power for sequential tests in clinical trials to
provide information on whether or not to futile a study. The algorithm
is based on methods by Jennison and Turnbull (2000) Chapter 10, page
207-220.

## Value

Object of class 'power.htest', a list of the arguments (including the
computed one) augmented with 'method' and 'note' elements.

- case.control:

  A vector for number of cases and controls

- n.total:

  Total number of sample size for the study

- cpower.low:

  Lower conditional power for one-sided futility analysis

- cpower.up :

  Upper conditional power for one-sided futility analysis

- cpower:

  Conditional power for two-sided test

- Power:

  Power of the test

- I.max:

  Maximum information at the final analysis

- zk:

  Standardized test statistics Zk at the k^th interim analysis

- time:

  Time of the k^th interim analysis

## References

Jennison C. and Turnbull B. W. (2000). Group Sequential methods
applications to clinical trials.

## Author

Bingshu E. Chen (bingshu.chen@queensu.ca)

## Note

'uniroot' is used to solve power equation for unknowns, so you may see
errors from it, notably about inability to bracket the root when invalid
arguments are given.

## See also

[`power.surv.test`](https://statapps.github.io/power.ctepd/reference/power.surv.test.md),
[`power.t.test`](https://rdrr.io/r/stats/power.t.test.html),
[`pwr.2p.test`](https://rdrr.io/pkg/pwr/man/pwr.2p.test.html)

## Examples

``` r
# Example
conditional.power(tk=0, theta=0.5, sig.level=0.05, power = 0.8, tm = 0.5)
#> Conditional power to reject null hypothesis H0: theta = 0
#> theta > 0 is transformed to -theta for one-sided test H1: theta=delta (<0)
#> One-sided conditional power at H1: theta=delta(<0): 28.5027305331055
#> 
#>      Conditional Power for sequential tests 
#> 
#>          cpower = 28.50273
#>              zk = 0
#>           theta = -0.5
#>           I.max = 24.73023
#>       sig.level = 0.05
#>           power = 0.8
#>            time = 0.5
#> 
#> NOTE: cpower is conditional power for one-side futility analysis.
#> 
```
