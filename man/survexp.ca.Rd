\name{survexp.ca}
\alias{survexp.ca}

\title{
  Canadian Census Data for the Expected Survival and Person Years
}
\description{
  Data from Statistics Canada for the expected survival and person years functions from year 2010 to 2012.
}

\details{
  survexp.ca for total Canadian population, by age and sex, 2010 to 2012. The table contains the annual hazard rate for a matched subject from the population.
}

\source{
  https://www150.statcan.gc.ca/n1/pub/84-537-x/2018001/xls/2010-2012_Tbl-eng.xlsx
}

\examples{
  data(survexp.ca)
  head(survexp.ca)
  is.ratetable(survexp.ca)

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

}

