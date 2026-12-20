############################################################################################
#
# Author:   Zhenxian Gong
# Crated:   May 3, 2016
# Revised:  Jun 14, 2016
#
# Versions history:  V0.1: sample size for univariate quantile regression
#                    v0.2: add sample size for multivariate quantile regression
#                          through a non-central chisquare test.
#
# Variance of the quanitle regression coefficient.
############################################################################################



############################################################################################
## Sample size for quantile regression

power.rq.test = function(n=NULL, x=NULL, sig.level=0.05,power=NULL, tau = 0.5,
                         beta = 1, sd = 1, dist="norm",kernel.smooth="norm",bw=NULL,
                         alternative = c("two.sided", "one.sided"), rho = 0, gamma = NULL,
                         sparsity = c("kernel", "diffquot"), conf = NULL, B.boot = 1000){
  #
  #x        is data in vector or matrix form
  #sig.level    is Type I error and power is Type II error
  #tau      is the desired quantile i.e 0.1,0.25,0.5,0.75,0.9
  #beta       is a vector of all estimated regression coefficients in quantile regression
  #sigm     is variance?
  #
  # dist    is the distribution of error term: normal ('norm'), Cauchy ('cauchy'),
  #         log-gamma ('gamma'), or a vector of residuals for kernel smoothing
  #
  # sparsity  for residuals: estimate s(tau) = 1/f(F^{-1}(tau)) by kernel smoothing
  #           ("kernel") or by the difference quotient with the Hall-Sheather bandwidth
  #           ("diffquot", as in quantreg's nid standard errors)
  # conf      for residuals: if given (e.g. 0.8), plan with the bootstrap upper conf
  #           limit of s(tau) from B.boot resamples of the residuals
  #Note that since we test the coefficient is 0 under null hypothesis, beta[pos] is also the
  #difference, delta in Section 1.3.3 of Sample Size Calculations in Clinical Research 2008
  if (sum(sapply(list(n, power), is.null)) != 1)
  stop("exactly one of 'n', 'power' must be NULL")
  if (sig.level<0||sig.level>1)
    stop("Type I error is between 0 and 1.")
  if(!is.null(power)) {
    if (power<0||power>1)
      stop("Type II error is between 0 and 1.")
  }

  # rho: correlation (multiple correlation) between the tested term(s) and
  # adjustment covariates not in x; the variance is inflated by 1/(1 - rho^2)
  if (!is.numeric(rho) || length(rho) != 1 || rho <= -1 || rho >= 1)
    stop("rho must be a single number between -1 and 1.")

  alternative = match.arg(alternative)
  sparsity = match.arg(sparsity)
  if (!is.null(conf) && (!is.numeric(conf) || length(conf) != 1 || conf <= 0 || conf >= 1))
    stop("conf must be a single number between 0 and 1.")
  tside = switch(alternative, one.sided = 1, two.sided = 2)

  NOTE = paste('Sample size based on ', x$method, 'method')
  METHOD = 'Sample size for quantile regression'
  pos = x$pos
  b   = beta[pos]
  # gamma: location-scale errors with scale X'gamma (NULL = iid errors)
  Vq  = .qrV(x, sd, tau, dist,kernel.smooth,bw,gamma=gamma,sparsity=sparsity,conf=conf,
             B.boot=B.boot)[pos, pos]/(1 - rho^2)
  df  = length(pos)

  p   = length(x$term)   # number of covariate terms (excluding intercept)

  if (df == 1) {
    # t-test for a single coefficient, n-p-1 df as in quantreg's summary.rq
    p.body = quote({
      1-pt(qt(1-sig.level/tside,n-p-1), ncp = b/(sqrt(Vq/n)), df=n-p-1)
    })
    n.min = p + 2
  } else {
    # Wald (F) test for several coefficients
    lambda = as.numeric(t(b)%*%solve(Vq)%*%b)
    p.body = quote({
      1-pf(qf(1-sig.level,df1 = df,df2 = n-p-1), ncp = n*lambda, df1=df,df2 = n-p-1)
    })
    n.min = p + 2
  }

  if (is.null(n)) {
    n = uniroot(function(n) eval(p.body) - power, c(n.min,1e+06))$root
    n = ceiling(n)
  } else if (n < n.min) {
    stop("Sample size has to be at least ", n.min, ".")
  }
  power = eval(p.body)

  if (!is.null(gamma)) NOTE = paste0(NOTE, '; location-scale errors, gamma = (',
                                     paste(gamma, collapse = ', '), ')')
  if (is.numeric(dist) && length(dist) > 1)
    NOTE = paste0(NOTE, '; sparsity from residuals (', sparsity,
                  if (!is.null(conf)) paste0(', bootstrap upper ', conf, ' limit'), ')')
  if (rho != 0) NOTE = paste0(NOTE, '; adjusted for covariates with rho = ', rho)
  structure(list(n = n, beta = beta, pos = pos, sd = sd, sig.level = sig.level,
                 power = power, alternative = alternative, note = NOTE,
                 method = METHOD), class = "power.htest")
}



########################################Examples##################################################
#
# Below are examples of using sample size for quantile regression, please do not delete
#
##############################################################################################
#beta = c(1, .23, -.015)
#x = rqfun(dist = "unif", pos = c(2, 3), term = c('2','3'),a= 3,b= 8, method = 'exact')
#pw = power.rq.test(x=x, power = 0.8, beta=beta, sd = 2)
#print(pw)
#plot(x, beta = beta)

# test multivariate Q:
#
# x is a class that describe the distribution and structure of X
# for example if I add a component "term" to x
# say x$term = c('1', '-1', 'sqrt', '2', 'log')
# and let x$dim = 2, x$pos = 5
# that means X = (1, x, x^-1, sqrt(x), x^2, log(x))
#

#tau = c(0.1,0.3,0.5,0.6,0.8)
#x = qrfun(mu = 5, sd = 3, dist = "norm", pos = 2, term = c('1'),a=NA,b=NA, method = 'exact')


##########Examples of using the sample size function ###############################

#n = samplesize(x, sig.level, power, tau[1], beta, sd, dist = "Mix", w)
#cat('tau = ', tau[16], 'n = ', n, '\n')

#x$sd = 0.8
#x$dist = 'norm'
#sd = 2
#checkX(x)

#plot(tau, n.tau, type = 'l')

#x$mu = 10
#x$sd = 0.8
#x$dist = 'norm'
#x$method = 'sim'
#x$term = c('1', '-1')
#checkX(x)
#Q = .getQs(x)
#print(Q)
#sd=c(2,3)
#n = samplesize(x, sig.level, power, tau = 0.4, beta=c(3, 5), sd, dist = "Mix", w)
