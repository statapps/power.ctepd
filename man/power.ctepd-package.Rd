\name{power.ctepd-package}
\alias{power.ctepd-package}
\alias{power.ctepd-doc}
\docType{package}
\title{
Power and Sample Size for Clinical Trials and Epidemiology
}
\description{
This package provides a set of tools for power and sample size calculations in clinical trials 
and epidemiology.
}
\details{
"power.ctepd" is an R package for power and sample size calculations in clinical trials and epidemiology.
Please use the following steps to install 'power.ctepd' package:

1. First, you need to install the 'devtools' package. You can skip this step if you have 'devtools' installed in your R. Invoke R and then type

  install.packages("devtools")

2. Load the devtools package.

  library(devtools)

3. Install "power.ctepd" package with R command

  install_github("statapps/power.ctepd")


Main functions:
\itemize{
  \item \code{\link{power.surv.test}}, \code{\link{power.2surv.test}}: one- and two-sample tests for survival data.
  \item \code{\link{conditional.power}}: conditional power for group sequential trials.
  \item \code{\link{n.pick.winner}}: pick-the-winner design for randomized phase II trials.
  \item \code{\link{power.pga.snp}}, \code{\link{power.pga.hap}}: case-control genetic association studies.
  \item \code{\link{power.fdr.tt}}: two-sample t-tests controlling the false discovery rate.
  \item \code{\link{power.rq.test}}: quantile regression.
  \item \code{\link{smr.ca}}: standardized mortality ratio using Canadian life tables.
}
}
\author{Bingshu E. Chen

Maintainer: Bingshu E. Chen <bingshu.chen@queensu.ca>
}
\references{
Simon, R., Wittes, R. E. and Ellenberg, S. S. (1985). Randomized phase II clinical trials. Cancer Treatment Reports, 69, 1375-1381.

Lawless, J. F. (1982). Statistical Models and Methods for Lifetime Data. John Wiley and Sons.

Koenker, R. (2005). Quantile Regression. Cambridge University Press.
}
\keyword{power.ctepd}
\seealso{
\code{power.t.test, }
\code{pwr.p.test, }
\code{pwr.2p.test}
}
\examples{
pw = power.surv.test(n = 75, s0 = 0.83, s1 = 0.92, sig.level = 0.1)
} 
