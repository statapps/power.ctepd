###################Define a Class of rqfun for qunatile regression function ###############
# example of usage:
#
#    x = rqfun(mu = 3, sd = 5)
#

########################Initiate regression function#####################################
rqfun = function(mu=0, sd=1, dist='norm', term=c('1'), pos=2, method='exact',
                         a=NA,  b=NA, B = 100000) {
  # B = number of random draws of x used by the simulation method ('sim')
  if (!is.numeric(B) || length(B) != 1 || B < 1)
    stop("'B' must be a positive number of simulation draws")
  x = list(mu=mu, sd=sd, dist=dist, term=term, pos=pos, method=method, B=round(B))
  if (x$dist == 'bin') {
    if (x$mu<0||x$mu>1)
      stop("Probability of binary distribution is between 0 and 1.")
    x$sd = sqrt(x$mu*(1-x$mu))
  }

  if (x$dist == 'unif') {
    if(is.na(a)|is.na(b)) {
      a = mu - sqrt(3)*sd
      b = mu + sqrt(3)*sd
    } else {
      x$mu = (a+b)/2
      x$sd = sqrt(1/12)*(b-a)
    }
    x$a = a
    x$b = b
  }
  class(x) = 'rqfun'
  return(x)
}

##################print summary of quantile regression function################################
# example of usage:
#
#    x = rqfun(a = 1, b = 10, dist = 'unif')
#    print(x)
#
print.rqfun = function(x, ...) {
  x.dim = length(x$term)
  pos = x$pos
  # labels for every term supported by .getQs()
  lab = c('1' = 'x', '-1' = '1/x', '-2' = '1/x^2', '1/sqrt' = '1/sqrt(x)',
          'sqrt' = 'sqrt(x)', '2' = 'x^2', '3' = 'x^3', 'exp' = 'e^x', 'log' = 'log(x)')
  x.lab = c('Intercept', ifelse(x$term %in% names(lab), lab[x$term], x$term))
  # column j of the design matrix is marked when j is in pos
  mark = ifelse(seq_along(x.lab) %in% pos, '*', '')
  cat('The covariate X has the following', x.dim+1, 'components:\n')
  cat(sprintf('    %-10s %s\n', x.lab, mark), sep = '')
  if (x$dist == 'unif') {
    cat('where x has a uniform distribution with a = ', x$a, 'and b = ', x$b, '\n')
  } else {
    cat('where x has a ', x$dist, 'distribution with mean = ', x$mu, 'and variance = ', (x$sd)^2, '\n')
  }
  if (x$method == 'exact')
    cat('Exact ')
  else
    cat('Simulation (B =', x$B, 'draws) ')
  cat('method is used to calculate matrix Q = E(t(X)%*%(X)).\n')
  cat('Term(s) with * will be used in sample size calculation\n')
  invisible(x)
}

#############Plot qunatile regression function curve #####################
# example of usage:
#
#    x = rqfun(mu = 3, sd = 5, term = c('sqrt', '1', '2'))
#    plot(x)
#
plot.rqfun = function(x, beta=NULL, B = 100, ...) {
  x.dim = length(x$term)
  if(is.null(beta))
    beta = rep(1, (x.dim+1))

  Qs = .getQs(x, B = B, X.return = TRUE)
  X = Qs$X
  plot(X[, 1], X[, -1]%*%beta, type = 'l', xlab = 'x', ylab = 'g(x)')
  bc = paste(beta[1])
  for(i in 1:x.dim)
    bc = paste(bc, ', ', beta[i+1])
  title(paste('Quantile regression function for \nbeta = (', bc, ').'))
}

###########Find the matrix Q by simulation method#######################
.getQs = function(x, B = x$B, X.return=FALSE) {
  # objects created before the B argument existed use 100000 draws
  if (is.null(B)) B = 100000
  # I removed set.seed because it was used in the main program.
  # We do not use set.seed multiple time in the simulation
  #set.seed(seed)
  xi = .rqXi(x, B)
  X = .rqX(x, xi)
  x.lab = colnames(X)
  Q =t(X)%*%X/B
  dimnames(Q) = list(x.lab, x.lab)

  if(X.return) {
    Xb = cbind(xi, X)
    Xb = Xb[1:min(B, 100), ]
    tmp = sort(Xb[, 1], index.return=TRUE)
    Xb = Xb[tmp$ix, ]
    return(list(Q=Q, X=Xb))
  } else {
    return(Q)
  }
}

###########Draw B values of the covariate x from its distribution#######
.rqXi = function(x, B) {
  switch(x$dist,
         norm = rnorm(B, x$mu, x$sd),
         bin  = rbinom(B, 1, x$mu),
         unif = runif(B, x$a, x$b),
         stop("x shall have a normal ('norm'), uniform ('unif') or binary ('bin') distribution."))
}

###########Design matrix (Intercept, terms of x) for covariate values xi#######
.rqX = function(x, xi) {
  x.dim    = length(x$term)
  X        = matrix(0, length(xi), x.dim+1)
  x.lab    = rep(' ', x.dim+1)
  X[, 1]   = 1
  x.lab[1] = 'Intercept'
  for (i in 1:x.dim) {
    j = i + 1
    if (x$term[i] == '1') {
      X[, j] = xi
      x.lab[j] = 'x'
    }
    if (x$term[i] == '-2') {
      # how to handle xi = 0?
      X[, j] = 1/xi^2
      x.lab[j] = '1/x^2'
    }
    if (x$term[i] == '-1') {
      # how to handle xi = 0?
      X[, j] = 1/xi
      x.lab[j] = '1/x'
    }
    if (x$term[i] == '1/sqrt') {
      if (min(xi)<=0)
        stop("Error: There is non-positive value in 1/sqrt term.")
      X[, j] = 1/xi^0.5
      x.lab[j] = '1/sqrt(x)'
    }

    if (x$term[i] == 'sqrt') {
      if (min(xi)<0)
        stop("Error: There is negative value in sqrt term.")
      X[, j] = xi^0.5
      x.lab[j] = 'sqrt(x)'
    }
    if (x$term[i] == '2') {
      X[, j] = xi^2
      x.lab[j] = 'x^2'
    }
    if (x$term[i] == '3') {
      X[, j] = xi^3
      x.lab[j] = 'x^3'
    }
    if (x$term[i] == 'exp') {
      X[, j] = exp(xi)
      x.lab[j] = 'e^x'
    }
    if (x$term[i] == 'log') {
      if (min(xi)<=0)
        stop("Error: There is non-positive value in log term.")
      X[, j] = log(xi)
      x.lab[j] = 'log(x)'
    }
  }
  colnames(X) = x.lab
  X
}

.getQe = function(x){
  # Matrix for polynomial of x
  if (x$dist=="norm"){
    u1 = x$mu
    u2 = x$mu^2 + x$sd^2
    u3 = x$mu^3 + 3*x$mu*x$sd^2
    u4 = x$mu^4 + 6*x$mu^2*x$sd^2 + 3*x$sd^4
    u5 = x$mu^5 + 10*x$mu^3*x$sd^2 + 15*x$mu*x$sd^4
    u6 = x$mu^6 + 15*x$mu^4*x$sd^2 + 45*x$mu^2*x$sd^4+15*x$sd^6
  }
  else if (x$dist=="unif"){
    if (is.na(x$a)&&is.na(x$b)){
      a = x$mu-sqrt(3)*x$sd
      b = x$mu+sqrt(3)*x$sd
    }
    else {
      a=x$a
      b=x$b
    }
    u1 = (a+b)/2
    u2 = (a^2+a*b+b^2)/3
    u3 = (a+b)*(a^2+b^2)/4
    u4 = (a^4+a^3*b+a^2*b^2+a*b^3+b^4)/5
    u5 = (b^6-a^6)/(6*(b-a))
    u6 = (b^7-a^7)/(7*(b-a))
  }
  else if (x$dist=="bin"){
    # Bernoulli(mu): x^k = x, so E(x^k) = mu for all k >= 1
    u1 = u2 = u3 = u4 = u5 = u6 = x$mu
  }
  else {
    stop("ERROR: x shall be normal, uniform or binary distribution.")
  }

  # exact Q needs E(x^(i+j)) for i, j <= 3, i.e. moments up to order 6
  if (!all(x$term %in% c('1', '2', '3')))
    stop("exact method only supports terms '1', '2', '3' (x, x^2, x^3); use method = 'sim'")

  Ex = c(1,u1,u2,u3,u4,u5,u6)
  d=length(x$term)+1
  x.power = matrix(c(0,as.numeric(x$term)), d, d)
  index = x.power+t(x.power)+1
  Q=matrix(Ex[index], d, d)
  return(Q)
}

##########################################################################
# Calculate the asymptotic variance matrix of quantile regression beta hat
#
.qrV=function(x, sd, tau, dist="norm",kernel.smooth="norm",bw,subint,gamma=NULL,
              sparsity="kernel",conf=NULL,B.boot=1000){
  #
  # x       Covariate
  # s       sd of error distribution
  # dist    distribution of error: "norm", "cauchy", "gamma" (log-gamma) or residuals
  # w       A vector of weights when d="Mix"
  # Q = E(t(X)%*%X) for the design (1, terms of x), for any number of terms.
  # The exact method needs polynomial terms ('1', '2', '3') and a normal,
  # uniform or binary x; otherwise fall back to simulation.
  exact.ok = all(x$term %in% c('1', '2', '3')) && x$dist %in% c('norm', 'unif', 'bin')
  if (x$method == 'sim') {
    Q = .getQs(x)
  } else if (exact.ok) {
    Q = .getQe(x)
  } else {
    message("Exact Q is not available for these terms/distribution; using simulation (method = 'sim').")
    Q = .getQs(x)
  }

  if (is.null(gamma)) {
    Q = solve(Q)
  } else {
    # location-scale errors, scale h(X) = X'gamma: sandwich D1^{-1} D0 D1^{-1}
    # D0 and D1 from the same covariate distribution (a normal x is truncated)
    D = .getD1(x, gamma)
    D1i = solve(D$D1)
    Q = D1i %*% D$D0 %*% D1i
  }
  if (is.character(dist)==TRUE){
  if (dist=="norm") {
    if (length(sd)>1)
      stop("Need a single number for standard deviation.")
    df2 = dnorm(qnorm(tau,0,sd),0,sd)^2
  }
  else if (dist=="cauchy") {
    if (length(sd)>1)
      stop("Need a single number for Cauchy scale parameter.")
    df2 = dcauchy(qcauchy(tau,0,sd),0,sd)^2
  }
  else if(dist=='gamma') {
    # Error Ui has Gamma distribution with Gamma(k, 1/k), Var(Ui) = 1/k = s^2
    # log(Yi) = x%*%beta + log(Ui) - log(U_tau)
    # Vi = logUi - logU_tau, Vi has density density U_tau*exp(v)*f_Ui(U_tau*exp(v))
    # V_tau = 0
    k = 1/sd^2
    U_tau = qgamma(tau,k,scale = 1/k)
    df2 = (U_tau*dgamma(U_tau,k,scale = 1/k))^2
  }
  else stop("dist must be 'norm', 'cauchy', 'gamma' or a numeric vector of residuals.")
  }
  else if(is.numeric(dist)==TRUE){
      df2=1/.sparsity(dist,tau,sparsity,kernel.smooth,bw,conf,B.boot)^2
  }
  Var = tau*(1-tau)/df2*Q
  return(Var)
}
##########D0 = E(XX') and D1 = E(XX'/h(X)), h(X) = X'gamma, for location-scale errors#######
# Binary x: exact (two support points). Otherwise x$B random draws of x; a normal
# x is truncated to mu +/- 3 sd so that h(X) can stay positive.
.getD1 = function(x, gamma) {
  if (x$dist == 'bin') {
    X = .rqX(x, c(0, 1))
    w = c(1 - x$mu, x$mu)
  } else {
    B = if (is.null(x$B)) 100000 else x$B
    xi = .rqXi(x, B)
    if (x$dist == 'norm') xi = xi[abs(xi - x$mu) <= 3*x$sd]
    X = .rqX(x, xi)
    w = rep(1/length(xi), length(xi))
  }
  if (length(gamma) != ncol(X))
    stop("gamma must have length ", ncol(X), " (intercept and one per term).")
  h = drop(X %*% gamma)
  if (any(h <= 0))
    stop("The scale X'gamma must be positive for every covariate value; ",
         "change gamma (a normal x is truncated to mu +/- 3 sd).")
  D0 = t(X) %*% (X*w)
  D1 = t(X) %*% (X*(w/h))
  dimnames(D0) = dimnames(D1) = list(colnames(X), colnames(X))
  list(D0 = D0, D1 = D1)
}

##########Sparsity s(tau) = 1/f(F^{-1}(tau)) estimated from residuals#####################
# method "kernel": 1/f-hat from kernel smoothing (.kerneldens);
# method "diffquot": difference quotient {Q(tau + h) - Q(tau - h)}/(2h) of the sample
#   quantiles with the Hall-Sheather (1988) bandwidth h, as in quantreg's nid standard errors.
# conf: if given, the bootstrap upper conf limit of s(tau) over B resamples of the residuals.
.sparsity = function(e, tau, method = "kernel", kernel.smooth = "norm", bw = NULL,
                     conf = NULL, B = 1000) {
  est = function(e) {
    if (method == "kernel") return(1/.kerneldens(e, tau, kernel.smooth, bw)$ftau)
    r = length(e)
    h = .hsbw(tau, r)
    h = min(h, tau - 0.5/r, 1 - tau - 0.5/r)    # keep tau +/- h inside the data
    q = quantile(e, c(tau - h, tau + h), names = FALSE)
    (q[2] - q[1])/(2*h)
  }
  s = est(e)
  if (!is.null(conf)) s = quantile(replicate(B, est(sample(e, replace = TRUE))), conf, names = FALSE)
  s
}
# Hall-Sheather bandwidth for the sparsity at tau from r observations (alpha = 0.05),
# as in quantreg::bandwidth.rq(hs = TRUE)
.hsbw = function(tau, r, alpha = 0.05) {
  x0 = qnorm(tau)
  r^(-1/3)*qnorm(1 - alpha/2)^(2/3)*((1.5*dnorm(x0)^2)/(2*x0^2 + 1))^(1/3)
}

.kerneldens<-function(dist, tau, kernel.smooth="norm", bw=NULL){
  n=length(dist)
  m = 100
  pt = (1:m)/(m+1)
  s = sd(dist)
  # default bandwidth: Silverman's (1986) rule, 0.9 min(sd, IQR/1.34) n^(-1/5)
  if(is.null(bw)) {
    bw = bw.nrd0(dist)
  }
  fplus=function(x) (x + abs(x))/2
  k0=function(x) dnorm(x)
  K0=function(x) pnorm(x)
  k1=function(x) dunif(x,-1/2,1/2) #also dunif(x+1/2)
  k2=function(x) (fplus(x+1)-2*fplus(x)+fplus(x-1))
  k3=function(x) ((fplus(x+3/2))^2-3*(fplus(x+1/2))^2+3*(fplus(x-1/2))^2-(fplus(x-3/2))^2)/2
  k4=function(x) ((fplus(x+2))^3-4*(fplus(x+1))^3+6*(fplus(x))^3-4*(fplus(x-1))^3+(fplus(x-2))^3)/6
  K1=function(x) punif(x,-1/2,1/2) #also punif(x+1/2)
  K2=function(x) ((fplus(x+1))^2-2*(fplus(x))^2+(fplus(x-1))^2)/2
  K3=function(x) ((fplus(x+3/2))^3-3*(fplus(x+1/2))^3+3*(fplus(x-1/2))^3-(fplus(x-3/2))^3)/6
  K4=function(x) ((fplus(x+2))^4-4*(fplus(x+1))^4+6*(fplus(x))^4-4*(fplus(x-1))^4+(fplus(x-2))^4)/24
  x = quantile(dist, pt)
  z=x%*%t(rep(1,n))-rep(1,m)%*%t(dist)
  # kernels: normal, and B-splines of order 1 to 4 (uniform, triangular, quadratic, cubic)
  if(kernel.smooth=="norm") {
    fsmooth=k0(z/bw)%*%rep(1,n)/(bw*n)
    Fsmooth=K0(z/bw)%*%rep(1,n)/n
  }
  else if (kernel.smooth=="unif"){
    fsmooth=k1(z/bw)%*%rep(1,n)/(bw*n)
    Fsmooth=K1(z/bw)%*%rep(1,n)/n
  }
  else if (kernel.smooth=="tri"){
    fsmooth=k2(z/bw)%*%rep(1,n)/(bw*n)
    Fsmooth=K2(z/bw)%*%rep(1,n)/n
  }
  else if (kernel.smooth=="quad"){
    fsmooth=k3(z/bw)%*%rep(1,n)/(bw*n)
    Fsmooth=K3(z/bw)%*%rep(1,n)/n
  }
  else if (kernel.smooth=="cubic"){
    fsmooth=k4(z/bw)%*%rep(1,n)/(bw*n)
    Fsmooth=K4(z/bw)%*%rep(1,n)/n
  }
  else stop("kernel.smooth must be 'norm', 'unif', 'tri', 'quad' or 'cubic'.")
  ftau = fsmooth[sum(Fsmooth <= tau)]
  kerinfo=list(x = x, fx = fsmooth, Fx=Fsmooth, ftau = ftau)
  return(kerinfo)
}
#m = 100
#rs = rchisq(m, 16)
#ki = .kerneldens(rs, 0.5, kernel.smooth="tri")
#hist(rs)
#plot(ki$x, ki$fx, type = 'l')
#lines(ki$x, dchisq(ki$x, 16))
