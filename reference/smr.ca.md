# Standard mortality ratio (SMR) for Canadian population

Modify the file from SMR in survexp.fr package to calculation standard
mortality ratio for Canadian population.

## Usage

``` r
smr.ca(time, event, age, sex, year = NULL, ratetable = survexp.ca, alpha = 0.05)
```

## Arguments

- time:

  Survival time

- event:

  Event status, 1 for death and 0 for alive

- age:

  Age of the subject

- sex:

  Gender of the subject, 1 for male and 2 for female, or "male" and
  "female"

- year:

  Calendar year of entry (e.g. 2008), one value or one per subject. Each
  year of follow-up uses the rates of the following calendar year; years
  outside the table use the nearest year in the table. Default NULL uses
  the first year in the table (2003 for survexp.ca)

- ratetable:

  Expected mortality rate table for Canadian population, default is
  survexp.ca

- alpha:

  Nominal level of confidence interval. Default is 0.05

## Details

See help file of SMR from 'survexp.fr' for details.

## Value

Object of class 'power.htest', a list of the arguments (including the
computed one).

- death:

  Number of death

- expected:

  Expected number of death in general population

- SMR.classic:

  SMR based on classic method, as in SMR from survexp.fr

- SMR.poisson:

  SMR based on Poisson method, as in SMR from survexp.fr

- can.haz:

  Expected canadian hazard rate of death (matched with age and gender)

## References

N. Breslow and N. Day, Statistical methods in cancer research, Volume
II - The design and analysis of cohort studies, World Health
Organization, 1987.

## Author

Bingshu E. Chen (bingshu.chen@queensu.ca)

## See also

[`SMR`](https://rdrr.io/pkg/survexp.fr/man/SMR.html),
[`survexp.us`](https://rdrr.io/pkg/survival/man/survexp.us.html),
[`survexp.fr`](https://rdrr.io/pkg/survexp.fr/man/survexp.fr.html).

## Examples

``` r
##
# smr = smr.ca(time, event, age, sex)
```
