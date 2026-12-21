# Sample size calculation for Simon's pick winner design

Calculate sample size of Simon's pick winner design or determine
probability of alternative hypothesis to obtain target power.

## Usage

``` r
n.pick.winner(n = NULL, k = 2, p0=NULL, p1=NULL, power=NULL, 
                tol = .Machine$double.eps^0.25)
```

## Arguments

- n:

  Number of sample size per arm

- k:

  Number of arms, k \> or = 2, default is k = 2

- p0:

  Response rate of the lower efficacy drug

- p1:

  Response rate of the best drug, p0 \< p1

- power:

  Probability of choosing the winner arm, power = 0.90 or higher is
  recommended

- tol:

  tol for uniroot function

## Details

These calculations use method proposed by R. Simon for pick winner
design for randomized phase II clinical trials.

Exactly one of the parameters 'n','power' and 'p1' must be passed as
NULL, and that parameter is determined from the others. Notice that the
last one has non-NULL default so NULL must be explicitly passed if you
want to compute it.

Since pick winner design is not a hypothesis test, there is not formal
comparison between arms. Therefore, the type I error rate (sig.level)
does not apply in this situation.

'pselect' in package 'clinfun' also provide the probability of slection
the winner arm but do not provide a direct solution for sample size.

## Value

Object of class 'power.htest', a list of the arguments (including the
computed one) augmented with 'method' and 'note' elements.

- n:

  Number of sample size per arm

- arm:

  Number of arms, the same as input k

- n.total:

  Number of total sample size = n\*arms

## References

Richard Simon, Robert E. Wittes and Susan S. Ellenberg. (1985).
Randomized phase II clinical Trials. Cancer Treat Rep. vol. 69, page
1375-1381.

## Author

Bingshu E. Chen (bingshu.chen@queensu.ca)

## Note

'uniroot' is used to solve power equation for unknowns, so you may see
errors from it, notably about inability to bracket the root when invalid
arguments are given.

## See also

[`power.surv.test`](https://statapps.github.io/power.ctepd/reference/power.surv.test.md),
[`power.t.test`](https://rdrr.io/r/stats/power.t.test.html),
[`pwr.p.test`](https://rdrr.io/pkg/pwr/man/pwr.p.test.html)

## Examples

``` r
## Example: sample size for a three arms study
n.pick.winner(power = 0.95, p0 = 0.2, p1 = 0.35, k =3 )
#> 
#>      Sample size for pick winner design 
#> 
#>               n = 64
#>            arms = 3
#>         n.total = 192
#>              p0 = 0.2
#>              p1 = 0.35
#>           power = 0.9504085
#> 
#> NOTE: Based on method by Richard Simon (1985).
#> 
```
