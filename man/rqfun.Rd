\name{rqfun}
\alias{rqfun}
\alias{plot.rqfun}
\alias{print.rqfun}

\title{
  rqfun object.
}
\description{
  Create a rqfun object for power.rq.test.
}
\usage{
  rqfun(mu=0, sd=1, dist='norm', term=c('1'), pos=2, method='exact', a=NA,  b=NA,
        B = 100000)
}
\arguments{
  \item{mu}{Mean of independent variable under univariate case.}
  \item{sd}{Standard deviation of independent variable under univariate case..}
  \item{dist}{The distribution which takes "norm" as normal and "unif" as uniform.}
  \item{term}{It takes a vector of strings of the form of integers or "log", "sqrt" and "exp" eg. term=c("1","-1","log", "sqrt") indicates there are 4 variables: x,1/x,log(x) and sqrt(x)}
  \item{pos}{The position of the regression coefficient(s) of interest (position of intercept is 1, but it is not important, so 1 is not recommended).}
  \item{method}{"exact" or "sim" which are the methods to compute variance of regression coefficients, "exact" method is recommended when variables are chosen from x,x^2,x^3,...,and x^5}
  \item{a}{If dist is "unif", this is the lower limit of uniform distribution. It is optional if "mu" and "sd" are already specified.}
  \item{b}{If dist is "unif", this is the upper limit of uniform distribution. It is optional if "mu" and "sd" are already specified.}
  \item{B}{Number of random draws of x used to approximate the matrix Q when \code{method = "sim"} (or when the exact method is not available). The simulation error of Q, and hence of the sample size, decreases with B, so use a large number (the default 100000 or more) in practice. Small values are only suitable for quick examples.}
}

\details{
  A \code{rqfun} object has \code{print} and \code{plot} methods.
  Printing the object (typing its name, or \code{print(x)}) lists the components of the
  covariate vector X (the intercept followed by the terms of x), marks with \code{*} the
  term(s) given by \code{pos} that are used in the sample size calculation, and reports the
  distribution of x and the method (exact or simulation, with the number of draws B) used
  to compute the matrix Q = E(X'X).
  \code{plot(x, beta = NULL, B = 100)} draws the quantile regression function
  g(x) = X'beta over B random values of x (at most 100 points are shown);
  when \code{beta} is \code{NULL} all coefficients are set to 1.
}

\value{
\code{rqfun} returns an object of class 'rqfun', a list with elements
  \item{mu}{Mean of the independent variable}
  \item{sd}{Standard deviation of the independent variable}
  \item{dist}{Distribution of the independent variable}
  \item{term}{Terms of x in the regression function}
  \item{pos}{Position(s) of the coefficient(s) of interest}
  \item{method}{Method used to compute the matrix Q}
  \item{B}{Number of simulation draws used when Q is computed by simulation}
  \item{a, b}{Limits of the uniform distribution (only when \code{dist = "unif"})}
\code{print.rqfun} prints a summary and returns \code{x} invisibly; \code{plot.rqfun} plots the regression function and returns \code{NULL}.
}

\examples{
  #Construct x: log(x) and 1/sqrt(x) need x > 0, so use a uniform x on (1, 9).
  #The exact method only supports x, x^2 and x^3, so use simulation here.
  #(B = 10 only keeps the example fast; use B = 100000 or more in practice)
  x = rqfun(dist = "unif", a = 1, b = 9, pos = 2, term = c('1','log','1/sqrt'),
            method = 'sim', B = 10)

  ## sample size to detect the linear term with 80\% power
  power.rq.test(x = x, power = 0.8, beta = c(1, 0.3, 0.5, 0.5))
}
    
