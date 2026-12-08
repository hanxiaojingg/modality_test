library(foreach)
library(doSNOW)
library(doRNG)

ncores <- max(1, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
doSNOW::registerDoSNOW(cl)

t1 <- Sys.time()

progress <- function(n) {
  
  elapsed <- as.numeric(
    difftime(Sys.time(), t1, units = "secs")
  )
  
  remaining <- elapsed / n * (nsim - n)
  
  cat(sprintf(
    "\rProgress: %d/%d (%.1f%%) | Elapsed: %.2f hrs | Remaining: %.2f hrs",
    n, nsim, 100*n/nsim,
    elapsed/3600, remaining/3600
  ))
  
  flush.console()
}

opts <- list(progress = progress)

sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog", "multimode"),
  .options.RNG = 1234,
  .options.snow = opts
) %dorng% {
  
  # Your existing simulation code
  
}













cvfit_diagnose <- function(amatl, hmat, cvec, b0, wmat, DtD, bspl, fold_assignments, lam_set = 10^(-3:6), lam_initial = 0.1) {
  
  n <- nrow(bspl)
  L <- length(unique(fold_assignments))
  
  # Construct QP matrices
  get_qp <- function(lam, cvec, n) {
    H <- hmat + lam*n^(-1/7)*DtD
    
    list(
      qmat = crossprod(wmat, H %*% wmat),
      zvec = crossprod(wmat, cvec - H %*% b0)
    )
  }
  
  # Find the best constraint configuration
  best_constraint <- function(qp) {
    crit <- sapply(amatl, function(a) {
      quadprog::solve.QP(
        qp$qmat, qp$zvec,
        a$amatw, a$bvec
      )$value
    })
    
    which.min(crit)
  }
  
  # 1. Select initial mode configuration
  qp <- get_qp(lam_initial, cvec, n)
  idx_initial <- best_constraint(qp)
  amat <- amatl[[idx_initial]]
  
  # 2. Cross-validation
  crit_cv <- sapply(lam_set, function(lam) {
    
    err <- sapply(seq_len(L), function(l) {
      
      bspl_train <- bspl[
        fold_assignments != l, , drop = FALSE
      ]
      
      bspl_val <- bspl[
        fold_assignments == l, , drop = FALSE
      ]
      
      n_train <- nrow(bspl_train)
      cvec_train <- colMeans(bspl_train)
      cvec_val <- colMeans(bspl_val)
      
      qp <- get_qp(lam, cvec_train, n_train)
      
      fit <- quadprog::solve.QP(
        qp$qmat, qp$zvec,
        amat$amatw, amat$bvec
      )
      
      bhat <- wmat %*% fit$solution + b0
      
      as.numeric(
        crossprod(bhat, hmat %*% bhat) -
          2*sum(cvec_val*bhat)
      )
    })
    
    mean(err)
  })
  
  # 3. Select optimal lambda
  idx <- which.min(crit_cv)
  lam <- lam_set[idx]
  
  # 4. Refit using the full sample
  qp <- get_qp(lam, cvec, n)
  
  idx_final <- best_constraint(qp)
  amat <- amatl[[idx_final]]
  
  fit <- quadprog::solve.QP(
    qp$qmat, qp$zvec,
    amat$amatw, amat$bvec
  )
  
  bhat <- wmat %*% fit$solution + b0
  
  # Unpenalized fitting criterion
  crit_unpen <- as.numeric(
    crossprod(bhat, hmat %*% bhat) -
      2*sum(cvec*bhat)
  )
  
  # Roughness
  roughness <- as.numeric(
    crossprod(bhat, DtD %*% bhat)
  )
  
  # Penalized fitting criterion
  crit <- crit_unpen +
    lam*n^(-1/7)*roughness
  
  list(
    bhat = bhat,
    lam = lam,
    crit = crit,
    crit_unpen = crit_unpen,
    crit_cv = crit_cv[idx],
    roughness = roughness,
    cv_curve = data.frame(
      lam = lam_set,
      crit_cv = crit_cv
    ),
    idx_initial = idx_initial,
    idx_final = idx_final
  )
}

diagnose_lambda <- function(x, lower = NULL, upper = NULL, eps = 0, epsrate = 1/7, nknots = NULL, lam_set = 10^(-3:6), L = 10) {
  sd = sd(x)
  y = x/sd
  #sd=1
  #y=x
  n = length(y)
  y = sort(y)
  if(is.null(lower)){
    if(n > 5){
      s1 = min(y) - max(diff(y))
      #s1 = min(y) - max(max(diff(y)),(max(y)-min(y))/8)
    } else {
      s1 = min(y)
    }
  } else {
    s1 = lower
  }
  
  if(is.null(upper)){
    if(n > 5){
      s2 = max(y) + max(diff(y))
      #s2 = max(y) + max(max(diff(y)),(max(y)-min(y))/8)
    } else {
      s2 = max(y)
    }
  } else {
    s2 = upper
  }
  if(is.null(nknots)){
    nknots=round(n^(1/7)*12)
    qy=as.numeric(quantile(y,1:nknots/(nknots+1)))
  }else{
    qy=as.numeric(quantile(y,1:nknots/(nknots+1)))
  }
  ####add more knots on both sides
  if(s1<qy[1]){
    maxgap=max(qy[1]-s1,diff(qy))
    k1= max(floor(log((qy[1]-s1)/3/(qy[2]-qy[1])+1, 3/2) ), round(maxgap*8/(s2-s1)))
    if(k1<2){
      qy = c(qy,s1)
    }else{
      gaps1 = (qy[2]-qy[1])*1.5^(0:(k1-1))
      gaps1 = (qy[1]-s1)*gaps1/sum(gaps1)
      qy = c(qy, qy[1] - head(cumsum(gaps1),-1), s1)
    }
  }
  qy = sort(qy)
  nknots = length(qy)
  if(s2>qy[nknots]){
    maxgap=max(s2-qy[nknots],diff(qy))
    k2=max(floor(log((s2-qy[nknots])/3/(qy[nknots]-qy[nknots-1])+1, 3/2) ), round(maxgap*8/(s2-s1)))
    if(k2<2){
      qy=c(qy,s2)
    }else{
      gaps2 = (qy[nknots]-qy[nknots-1])*1.5^(0:(k2-1))
      gaps2 = (s2-qy[nknots])*gaps2/sum(gaps2)
      qy = c(qy, qy[nknots]+head(cumsum(gaps2),-1), s2)
    }
  }
  qy = sort(qy)
  ####add more knots between the two modes
  d=min(diff(qy))
  dd=floor(diff(qy)/min(diff(qy)))
  m1=min(which(dd<=2))
  m2=max(which(dd<=2))
  if(sum(dd[m1:m2]>10)>0){ for(i in which(dd[m1:m2]>10)){qy=c(qy,(qy[m1+i-1]+qy[m1+i])/2)}
  }
  kn=sort(qy)
  yp=0:4000/4000*(s2-s1)+s1
  ## do no delete, might cause rounding issue
  s1=min(s1,min(yp))
  s2=max(s2,max(yp))
  m=length(kn)+1
  bspl=bSpline(y,degree=2,knots=kn[2:(m-2)],Boundary.knots=c(s1,s2),intercept=TRUE)
  bp=bSpline(yp,degree=2,knots=kn[2:(m-2)],Boundary.knots=c(s1,s2),intercept=TRUE)
  bk=bSpline(kn,degree=2,knots=kn[2:(m-2)],Boundary.knots=c(s1,s2),intercept=TRUE)
  slopes=bSpline(kn,degree=2,derivs=1,knots=kn[2:(m-2)],Boundary.knots=c(s1,s2),intercept=TRUE)
  knm=(kn[-1]+kn[-length(kn)])/2
  D2=bSpline(knm,degree=2,derivs=2,knots=kn[2:(m-2)],Boundary.knots=c(s1,s2),intercept=TRUE)
  ###  make all basis functions integrate to one
  dp=yp[2]-yp[1]
  avec=1:m
  for(i in 1:m){avec[i]=sum(bp[,i])*dp}
  for(i in 1:m){
    bspl[,i]=bspl[,i]/avec[i]
    bp[,i]=bp[,i]/avec[i]
    bk[,i]=bk[,i]/avec[i]
    slopes[,i]=slopes[,i]/avec[i]
    D2[,i]=D2[,i]/avec[i]
  }
  av1=avec
  avec=rep(1,m)
  hmat=crossprod(bp) * dp
  b0=rep(1/m,m)
  cvec=colMeans(bspl)
  wmat=matrix(0,nrow=m,ncol=m-1)
  for(i in 1:(m-1)){wmat[i,i]=-1;wmat[i+1,i]=1}
  
  D1=matrix(0,m-3,m-2)
  for(i in 1:(m-3)){D1[i,i]=-1;D1[i,i+1]=1}
  D=D1%*%D2
  
  ## unimodal amat list
  amatl1=list()
  ## mode between t_k and t_{k+1} where k=1,...,m-2
  for(k in 1:2){
    amat=matrix(0,nrow=m+1,ncol=m)
    amat[1:k,]=slopes[1:k,]
    amat[(k+1):(k+2),]=-slopes[(k+1):(k+2),]
    amat[(k+3):(m-1),]=-slopes[(k+3):(m-1),]-eps/n^epsrate*bk[(k+3):(m-1),]
    amat[m,1]=1
    amat[m+1,m]=1
    #epsvec=c(rep(eps/n^(2/7)/diff(range(kn))^2,k-1),0,0,rep(eps/n^(2/7)/diff(range(kn))^2,m-k-2),0,0)
    #amatl1[[k]]=list(amatw=t(amat%*%wmat), epsbvec=epsvec-amat%*%b0)
    amatl1[[k]]=list(amatw=t(amat%*%wmat), bvec= -amat %*% b0)
  }
  for(k in 3:(m-4)){
    amat=matrix(0,nrow=m+1,ncol=m)
    amat[1:(k-2),]=slopes[1:(k-2),]-eps/n^epsrate*bk[1:(k-2),]
    amat[c(k-1,k),]=slopes[c(k-1,k),]
    amat[c(k+1,k+2),]=-slopes[c(k+1,k+2),]
    amat[(k+3):(m-1),]=-slopes[(k+3):(m-1),]-eps/n^epsrate*bk[(k+3):(m-1),]
    amat[m,1]=1
    amat[m+1,m]=1
    #epsvec=c(rep(eps/n^(2/7)/diff(range(kn))^2,k-1),0,0,rep(eps/n^(2/7)/diff(range(kn))^2,m-k-2),0,0)
    #amatl1[[k]]=list(amatw=t(amat%*%wmat), epsbvec=epsvec-amat%*%b0)
    amatl1[[k]]=list(amatw=t(amat%*%wmat), bvec= -amat %*% b0)
  }
  for(k in (m-3):(m-2)){
    amat=matrix(0,nrow=m+1,ncol=m)
    amat[1:(k-2),]=slopes[1:(k-2),]-eps/n^epsrate*bk[1:(k-2),]
    amat[c(k-1,k),]=slopes[c(k-1,k),]
    amat[c(k+1,m-1),]=-slopes[c(k+1,m-1),]
    amat[m,1]=1
    amat[m+1,m]=1
    #epsvec=c(rep(eps/n^(2/7)/diff(range(kn))^2,k-1),0,0,rep(eps/n^(2/7)/diff(range(kn))^2,m-k-2),0,0)
    #amatl1[[k]]=list(amatw=t(amat%*%wmat), epsbvec=epsvec-amat%*%b0)
    amatl1[[k]]=list(amatw=t(amat%*%wmat), bvec= -amat %*% b0)
  }
  ## mode at t_1 and t_{m-1}
  ## for amat_{m-1} and amat_m
  amatt1 = rbind(-slopes,c(rep(0,m-1),1))
  amatt1[3:(m-1),] = -slopes[3:(m-1),]-eps/n^epsrate*bk[3:(m-1),]
  amattm1 = rbind(slopes,c(1, rep(0,m-1)))
  amattm1[1:(m-3),]=slopes[1:(m-3),]-eps/n^epsrate*bk[1:(m-3),]
  amatl1[[m-1]]=list(amatw = t(amatt1%*%wmat), bvec = -amatt1 %*% b0 )
  amatl1[[m]]=list(amatw = t(amattm1%*%wmat), bvec = -amattm1 %*% b0)
  ## bimodal amat list
  ## triplets (i,j,k) where i<j<k 
  trips=matrix(0,nrow=choose(m,3),ncol=3)
  nr=0
  amatl2=list()
  ## modes and antimodes between t_i and t_{i+1}, t_j and t_{j+1}, t_k and t_{k+1}, k<=m-2
  for(i in 1:(m-6)){
    for(j in (i+2):(m-4)){
      for(k in (j+2):(m-2)){
        nr=nr+1
        trips[nr,]=c(i,j,k)
        amat=matrix(0,m+3,m)
        amat[1:(m-1),1:m]=slopes
        amat[(i+1):j,]=-slopes[(i+1):j,]
        amat[k:(m-1),]=-slopes[k:(m-1),]
        amat[m,1]=1
        amat[m+1,m]=1
        amat[m+2,]=bk[j,]
        amat[m+3,]=bk[j+1,]
        amatl2[[nr]]=list(amatw = t(amat %*% wmat), bvec = -amat %*% b0)
      }
    }
  }
  ## modes at the lower endpoint, i.e. i=1 and mode is at t_1
  for(j in 3:(m-4)){
    for(k in (j+2):(m-2)){
      nr=nr+1
      trips[nr,]=c(1,j,k)
      amat=matrix(0,m,m)
      amat[1:(m-1),1:m]=slopes
      amat[1:j,]=-slopes[1:j,]
      amat[(k+1):(m-1),]=-slopes[(k+1):(m-1),]
      amat[m,m]=1
      amatl2[[nr]]=list(amatw = t(amat %*% wmat), bvec = -amat %*% b0)
    }
  }
  ## modes at upper endpoint, i.e. k=m-2 and mode is at t_{m-1}
  for(i in 1:(m-6)){
    for(j in (i+2):(m-4)){
      nr=nr+1
      trips[nr,]=c(i,j,m-2)
      amat=matrix(0,m,m)
      amat[1:(m-1),1:m]=slopes
      amat[(i+1):j,]=-slopes[(i+1):j,]
      amat[m,1]=1
      amatl2[[nr]]=list(amatw = t(amat %*% wmat), bvec = -amat %*% b0)
    }
  }
  ## both modes at the endpoints
  for(j in 3:(m-4)){
    nr=nr+1
    trips[nr,]=c(1,j,m-2)
    amat=matrix(0,m-1,m)
    amat[1:(m-1),1:m]=slopes
    amat[1:j,]=-slopes[1:j,]
    amatl2[[nr]]=list(amatw = t(amat %*% wmat), bvec = -amat %*% b0)
  }
  trips = trips[1:nr,,drop=FALSE]
  
  
  ##  get unimodal
  DtD = crossprod(D)
  DtD = DtD/max(abs(DtD))
  
  # Use identical folds for both models
  fold_assignments <- sample(
    rep(seq_len(L), length.out = n)
  )
  
  # Unimodal CV
  ans1 <- cvfit_diagnose(
    amatl1, hmat, cvec, b0, wmat, DtD, bspl,
    fold_assignments = fold_assignments,
    lam_set = lam_set
  )
  
  # Bimodal CV
  ans2 <- cvfit_diagnose(
    amatl2, hmat, cvec, b0, wmat, DtD, bspl,
    fold_assignments = fold_assignments,
    lam_set = lam_set
  )
  
  # Return diagnostic results
  list(
    summary = data.frame(
      model = c("Unimodal", "Bimodal"),
      lam = c(ans1$lam, ans2$lam),
      crit_cv = c(ans1$crit_cv, ans2$crit_cv),
      crit = c(ans1$crit, ans2$crit),
      crit_unpen = c(
        ans1$crit_unpen, ans2$crit_unpen
      ),
      roughness = c(
        ans1$roughness, ans2$roughness
      )
    ),
    
    cv_curve = data.frame(
      lam = lam_set,
      unimodal = ans1$cv_curve$crit_cv,
      bimodal = ans2$cv_curve$crit_cv
    ),
    
    xp = yp*sd,
    fhat1 = as.numeric(bp %*% ans1$bhat)/sd,
    fhat2 = as.numeric(bp %*% ans2$bhat)/sd,
    kn = kn*sd
  )
}


set.seed(1234)

n <- 200
z <- runif(n)

x <- rchisq(n, 5)
x[z < 0.5] <- rchisq(sum(z < 0.5), 15)

ans <- diagnose_lambda(
  x,
  eps = 0,
  nknots = round(6*n^(1/7))
)

ans$summary
ans$cv_curve

with(ans$cv_curve, {
  plot(
    lam, unimodal,
    log = "x",
    type = "b",
    col = "blue",
    ylim = range(unimodal, bimodal),
    xlab = expression(lambda),
    ylab = "CV criterion"
  )
  
  lines(lam, bimodal, type = "b", col = "red")
  
  legend(
    "topright",
    legend = c("Unimodal", "Bimodal"),
    col = c("blue", "red"),
    lty = 1,
    pch = 1
  )
})



library(foreach)
library(doParallel)
library(doRNG)

nsim <- 1000
n <- 200
d_values <- c(15,18,20,24)
lam_set <- 10^(-3:6)

ncores <- max(1, parallel::detectCores()-1)
cl <- parallel::makeCluster(ncores)
registerDoParallel(cl)

sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog"),
  .options.RNG = 1234
) %dorng% {
  
  z <- runif(n)
  u <- runif(n)
  
  do.call(rbind, lapply(d_values, function(d) {
    
    x <- qchisq(u, df = 5)
    x[z < 0.5] <- qchisq(u[z < 0.5], df = d)
    
    ans <- diagnose_lambda(
      x,
      eps = 0,
      nknots = round(6*n^(1/7)),
      lam_set = lam_set
    )
    
    data.frame(
      r = r,
      n = n,
      d = d,
      lam_uni = ans$summary$lam[1],
      lam_bi = ans$summary$lam[2],
      cv_uni = ans$summary$crit_cv[1],
      cv_bi = ans$summary$crit_cv[2],
      crit_uni = ans$summary$crit[1],
      crit_bi = ans$summary$crit[2]
    )
  }))
}

stopCluster(cl)
registerDoSEQ()

sim_result$log_lam_ratio <- with(
  sim_result, log10(lam_uni/lam_bi)
)

sim_result$cv_diff <- with(
  sim_result, cv_uni-cv_bi
)

sim_result$crit_diff <- with(
  sim_result, crit_uni-crit_bi
)
#library(dplyr)

sim_summary <- sim_result %>%
  group_by(n, d) %>%
  summarise(
    median_lam_uni = median(lam_uni),
    median_lam_bi = median(lam_bi),
    prop_same_lam = mean(lam_uni == lam_bi),
    prop_larger_lam_uni = mean(lam_uni > lam_bi),
    prop_larger_lam_bi = mean(lam_uni < lam_bi),
    prop_smaller_cv_uni = mean(cv_uni < cv_bi),
    mean_cv_diff = mean(cv_diff),
    mean_crit_diff = mean(crit_diff),
    .groups = "drop"
  )

sim_summary

