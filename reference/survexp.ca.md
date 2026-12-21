# Canadian Census Data for the Expected Survival and Person Years

Data from Statistics Canada for the expected survival and person years
functions from year 2010 to 2012.

## Details

survexp.ca for total Canadian population, by age and sex, 2010 to 2012.
The table contains the annual hazard rate for a matched subject from the
population.

## Source

https://www150.statcan.gc.ca/n1/pub/84-537-x/2018001/xls/2010-2012_Tbl-eng.xlsx

## Examples

``` r
  data(survexp.ca)
  head(survexp.ca)
#> Rate table with dimension(s): age sex year 
#> , , 2003
#> 
#>           male       female
#> 0 1.548519e-05 1.333839e-05
#> 1 8.536808e-07 8.805325e-07
#> 2 6.886532e-07 6.055304e-07
#> 3 5.510417e-07 4.404699e-07
#> 4 4.684774e-07 3.303989e-07
#> 5 4.134290e-07 2.753629e-07
#> 
#> , , 2004
#> 
#>           male       female
#> 0 1.554026e-05 1.347596e-05
#> 1 8.812411e-07 7.704892e-07
#> 2 6.886670e-07 5.504822e-07
#> 3 5.510584e-07 4.129343e-07
#> 4 4.684868e-07 3.028550e-07
#> 5 4.134373e-07 2.478179e-07
#> 
#> , , 2005
#> 
#>           male       female
#> 0 1.523739e-05 1.325586e-05
#> 1 8.536036e-07 7.153895e-07
#> 2 6.610372e-07 5.229029e-07
#> 3 5.234343e-07 3.853608e-07
#> 4 4.408644e-07 3.303524e-07
#> 5 3.858146e-07 2.753241e-07
#> 
#> , , 2006
#> 
#>           male       female
#> 0 1.529246e-05 1.298076e-05
#> 1 8.811613e-07 6.327715e-07
#> 2 6.610505e-07 4.953145e-07
#> 3 5.234449e-07 4.128347e-07
#> 4 4.133166e-07 3.303126e-07
#> 5 3.582618e-07 3.028215e-07
#> 
#> , , 2007
#> 
#>           male       female
#> 0 1.496210e-05 1.267818e-05
#> 1 8.259807e-07 6.051897e-07
#> 2 6.334271e-07 4.952547e-07
#> 3 4.958278e-07 4.127807e-07
#> 4 4.132584e-07 3.577972e-07
#> 5 3.582078e-07 3.027880e-07
#> 
#> , , 2008
#> 
#>           male       female
#> 0 1.465930e-05 1.281571e-05
#> 1 7.983557e-07 5.501946e-07
#> 2 6.058045e-07 4.677570e-07
#> 3 4.957579e-07 3.852678e-07
#> 4 4.132002e-07 3.578008e-07
#> 5 3.581573e-07 3.027880e-07
#> 
#> , , 2009
#> 
#>           male       female
#> 0 1.460425e-05 1.267818e-05
#> 1 8.258728e-07 5.776782e-07
#> 2 6.333379e-07 4.677335e-07
#> 3 4.957530e-07 3.852523e-07
#> 4 3.856477e-07 3.027333e-07
#> 5 3.305984e-07 2.752439e-07
#> 
#> , , 2010
#> 
#>           male       female
#> 0 1.446663e-05 1.243064e-05
#> 1 8.258312e-07 5.776260e-07
#> 2 6.057679e-07 4.401778e-07
#> 3 4.681852e-07 3.576966e-07
#> 4 3.856244e-07 3.026998e-07
#> 5 3.030287e-07 2.476884e-07
#> 
#> , , 2011
#> 
#>           male       female
#> 0 1.438406e-05 1.221062e-05
#> 1 7.982754e-07 6.601009e-07
#> 2 5.782069e-07 4.676677e-07
#> 3 4.130797e-07 3.576822e-07
#> 4 3.305086e-07 2.751719e-07
#> 5 2.754543e-07 2.476784e-07
#> 
  is.ratetable(survexp.ca)
#> [1] TRUE

  ### generate simulated data
  #library('power.ctepd')
  #data(survexp.ca)
  time = c(1, 2, 4, 5, 9)
  event = c(1, 1, 0, 1, 1)
  year = c(2008, 2009, 2010, 2008, 2010)
  age = c(60, 56, 70, 65, 61)
  sex=c('female', 'male', 'female', 'female', 'male')

  ### fit smr model
  fit = smr.ca(time, event, age, sex, year)

  ### survival curve for Canadian population
  St = c(1, exp(-cumsum(fit$can.haz)))

  sft = survfit(Surv(time, event)~1)

  plot(sft,  ylab = 'Survival Probability', xlab = 'Years',
                  xlim = c(0, 10), conf.int = FALSE, lwd = 4, col = 'red')
  lines(0:10, St, lwd = 4, col = 'blue')
  legend(1, 0.4, c('Simulated patients', 'Canadian population'),
                  lwd = c(4, 4), col=c('red', 'blue'))

```
