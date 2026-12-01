###Below is a method using Exponential approximation
#
# Modify the file from SMR in survexp.fr package
#
# Note: survexp.ca is a 'ratetable' (age x sex x year) of DAILY hazards
# (age cutpoints are in days), so rates are converted to annual hazards
# by multiplying by 365.25. Row 1 of the table is age 0.
#
# survexp.ca is lazy-loaded package data, used as the default ratetable
utils::globalVariables("survexp.ca")

smr.ca = function(time, event, age, sex, ratetable = survexp.ca, alpha = 0.05) {
  n = length(age)
  max.row = dim(ratetable)[1]
  # annual hazard for row r (row 1 = age 0); ages beyond the table use the last row
  haz = function(r, s) ratetable[pmin(r, max.row), s, 1] * 365.25

  age  = floor(age)    # completed years of age at entry
  fu.y = floor(time)   # duration of follow-up, full years.
  fu.p = time - fu.y   # duration of follow-up, partial year.
  
  # Expected death from population
  E = 0
  can.haz = rep(0, 10)
  names(can.haz) = 0:9
  for(i in 1:n) {
    # annual hazards for ages age[i], ..., age[i]+9 (rows age[i]+1, ..., age[i]+10)
    can.haz = can.haz + haz((age[i]+1):(age[i]+10), sex[i])
    lambda = 0
    # total risk, full years: during year j the subject is age[i]+j-1, i.e. row age[i]+j
    if(fu.y[i]>0) {
      for (j in 1:fu.y[i])
        lambda = lambda + haz(age[i]+j, sex[i])
    }
    
    # total risk, partial years: age age[i]+fu.y[i], i.e. row age[i]+fu.y[i]+1
    lambda = lambda + haz(age[i]+fu.y[i]+1, sex[i])*fu.p[i]
    
    # expected number of death (person-years method): sum of cumulative hazards
    E = E + lambda
  }
  can.haz = can.haz/n
  D = sum(event)
  SMR  = D/E
  if (D > 0)
    SMR.lo = D/E * (1 - 1/9/D - qnorm(1 - alpha/2)/3/sqrt(D))^3
  else
    SMR.lo = 0
  SMR.up = (D + 1)/E * (1 - 1/9/(D + 1) + qnorm(1 - alpha/2)/3/sqrt(D + 1))^3
  if (E >= 10) {
    chisq = ((abs(D - E) - 0.5)^2)/E
  }
  else {
    Mstar = ifelse(D >= E, D, D + 1)
    chisq = 9 * Mstar * (1 - (1/(9 * Mstar)) - ((E/Mstar)^(1/3)))^2
  }
  p.value = 1 - pchisq(chisq, 1)
  SMR.classic = list(SMR = SMR, SMR.lo = SMR.lo, SMR.up = SMR.up, p.value = p.value)
  
  fit = glm(D ~ 1 + offset(log(E)), family = poisson)
  coefs = summary(fit)$coefficients
  SMR = exp(coefs[1, 1])
  SMR.lo = exp(coefs[1, 1] - qnorm(1 - alpha/2) * coefs[1, 2])
  SMR.up = exp(coefs[1, 1] + qnorm(1 - alpha/2) * coefs[1, 2])
  p.value = coefs[1, 4]
  SMR.poisson = list(SMR = SMR, SMR.lo = SMR.lo, SMR.up = SMR.up, p.value = p.value)
  fit = structure(list(death = D, expected = E, SMR.classic = SMR.classic, SMR.poisson = SMR.poisson, 
              can.haz =can.haz), class = "power.htest")
  return(fit)
}
