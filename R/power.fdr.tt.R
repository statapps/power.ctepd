power.fdr.tt = function(n1=NULL, cc.ratio=1, pi0=0.99, fdr=0.05, delta=NULL, power = NULL, 
             sigma = 1, tol = .Machine$double.eps^0.25) {
  
  if (sum(sapply(list(n1, delta, power), is.null)) != 1) 
    stop("exactly one of 'n1', 'delta', 'power', must be NULL")
  
  Lambda = fdr/(1-fdr)*(1-pi0)/pi0
  cg = 1.96
  n0 = n1
  
  p.body = quote({
    n0 = floor(n1*cc.ratio)
    n  = n1 + n0 - 2
    theta = delta/(sigma*sqrt(1/n1+1/n0))
    cg = uniroot(function(x) {
      suppressWarnings(2*pt(-x, n)/(1-pt(x, n, theta)+pt(-x, n, theta))) - Lambda
    }, c(0.0000001, 100), tol = 0.001)$root
    suppressWarnings(1-pt(cg, n, theta)+pt(-cg, n, theta))
  })
  
  if(is.null(power))
    power = eval(p.body)
  else if (is.null(n1)) {
    # smallest integer n1 with power >= target. Power is evaluated only at
    # integers; a failed evaluation (no critical value controls the FDR, which
    # happens for very small n) counts as not reaching the target.
    pw = function(n1) {
      p = try(eval(p.body), silent = TRUE)
      if (inherits(p, "try-error") || !is.finite(p)) -Inf else p
    }
    # smallest valid n1: at least 1 control and 1 degree of freedom
    n.min = 1
    while (floor(n.min*cc.ratio) < 1 || n.min + floor(n.min*cc.ratio) - 2 < 1)
      n.min = n.min + 1
    # double n1 until the target is reached, then bisect on integers
    n.lo = n.min - 1
    n.hi = n.min
    while (pw(n.hi) < power) {
      n.lo = n.hi
      n.hi = 2*n.hi
      if (n.hi > 1e7) stop("power cannot be reached with n1 <= 1e7")
    }
    while (n.hi - n.lo > 1) {
      n.mid = floor((n.lo + n.hi)/2)
      if (pw(n.mid) >= power) n.hi = n.mid else n.lo = n.mid
    }
    n1 = n.hi
  }
  else if (is.null(delta))
    delta = uniroot(function(delta) eval(p.body) - power, c(0.001, 10), 
                 extendInt="upX", tol = tol)$root
  
  power = eval(p.body)
  
  NOTE = 'Based on two sample t-tst'
  METHOD = 'Power for Micro-array with FDR'
  
  structure(list(case.control = c(n1, n0), n.total = n0+n1, fdr = fdr, pi0 = pi0, c.reject = cg, 
                 Lambda = Lambda, power = power, delta = delta, sigma = sigma,
                 note = NOTE, method = METHOD), class = "power.htest")

}
