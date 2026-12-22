\name{run.rq.app}
\alias{run.rq.app}

\title{
  Shiny calculator for quantile regression sample size and power.
}
\description{
  Launch a web-based calculator for \code{\link{power.rq.test}}. Users who are not
  familiar with R can define the covariate (as in \code{\link{rqfun}}), the quantile,
  the effect sizes and the error distribution, or upload residuals from a pilot study,
  and see the sample size or power update as the inputs change.
  An online version of the app is available at
  \url{https://statapps-qreg-samplesize.share.connect.posit.cloud/}.
}
\usage{
  run.rq.app(...)
}
\arguments{
  \item{...}{Further arguments passed to \code{runApp} in package \pkg{shiny}, for
    example \code{port} or \code{launch.browser}.}
}
\details{
The left panel defines the covariate object, the middle panel the test (power or
sample size, significance level, quantile, error standard deviation, delta for each
covariate term, and the error distribution or a residual file for kernel smoothing),
and the right panel shows the result. A residual file should be a plain text file
with one column of numbers. Package \pkg{shiny} must be installed.
}
\value{
  Called for its side effect of running the app; returns when the app is closed.
}
\references{
Gong, Z. and Chen, B. E. (2026). Power and sample size for quantile regression with homoscedastic and location-scale errors. arXiv:2612.33825. \doi{10.48550/arXiv.2612.33825}

Gong, Z. (2016). Estimation of Sample Size and Power for Quantile Regression.
Master's report, Queen's University.
}
\seealso{
  \code{\link{power.rq.test}}, \code{\link{rqfun}}
}
\examples{
if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
  run.rq.app()
}
}
