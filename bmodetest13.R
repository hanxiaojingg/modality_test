
bmodetest <- function(
    x,
    lower = NULL,
    upper = NULL,
    B = 400,
    lam1 = NULL,
    lam2 = NULL,
    eps = 0,
    epsrate = 1/7,
    nknots = round(6*n^(1/7)),
    cv = TRUE,
    parallel = FALSE,
    lam0 = NULL,
    oracle_cdf = NULL
){}

if(!is.null(oracle_cdf)){
  
  # Oracle bootstrap
  # yp is on the standardized scale
  # oracle_cdf is defined on the original scale
  
  cdf1 = oracle_cdf(yp*sd)
  
  # Truncate the true distribution to estimated support
  cdf1 = cdf1 - cdf1[1]
  cdf1 = cdf1/tail(cdf1, 1)
  
}else{
  
  if(is.null(lam0) || lam0 == ans1$lam){
    
    # Original bootstrap sampling density
    fhat0 = fhat1
    
  }else{
    
    # Additional unimodal density estimate
    ans0 = umfit(
      y, kn, amatl1, hmat, cvec,
      slopes, b0, wmat, DtD, bspl,
      lam = lam0,
      eps = eps,
      cv = FALSE
    )
    
    fhat0 = pmax(round(bp %*% ans0$bhat, 6), 0)
  }
  
  # Construct CDF from the selected null density
  # Retain the original numerical integration approach
  cdf1 = cumsum(as.numeric(fhat0))
  cdf1 = cdf1 - cdf1[1]
  cdf1 = cdf1/tail(cdf1, 1)
}

cdf1 = as.numeric(cdf1)

stopifnot(
  all(is.finite(cdf1)),
  all(diff(cdf1) >= 0),
  abs(cdf1[1]) < 1e-10,
  abs(tail(cdf1, 1) - 1) < 1e-10
)