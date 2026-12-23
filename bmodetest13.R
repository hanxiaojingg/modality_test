
#################################################
library("splines2")
library("quadprog")
library("doParallel")
library("diptest")
library("moments")
library("multimode")
#############################################################
#' @param x A vector of observed samples
#' @param lower lower bound of the support
#' @param upper upper bound of the support
#' @param B the number of replicates used in the test
#' @param lam the smoothing penalty parameter
#' @param eps customized penalty parameter for 'flat spot' slope
#' @param epsrate  the actual value used is eps/n^epsrate
#' @param nknots initial number of knots, default = NULL
#' @param cv default = TRUE, whether use cross validation to find lambda
#' @param parallel default = TRUE, whether use parallel for sampling
##############################################################
bmodetest <- function(x ,lower = NULL, upper = NULL,B=400,lam1=NULL,lam2=NULL,eps=0,epsrate=1/7,nknots=round(6*n^(1/7)),K = 8,cv=TRUE, parallel=FALSE,    lam0 = NULL,
                      oracle_cdf = NULL){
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
    k1= max(floor(log((qy[1]-s1)/3/(qy[2]-qy[1])+1, 3/2) ), round(maxgap*K/(s2-s1)))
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
    k2=max(floor(log((s2-qy[nknots])/3/(qy[nknots]-qy[nknots-1])+1, 3/2) ), round(maxgap*K/(s2-s1)))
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
  ans2=bmfit(y,kn,amatl2,hmat,cvec,slopes,b0,wmat,DtD,bspl,lam2,cv=cv)
  ans1=umfit(y,kn,amatl1,hmat,cvec,slopes,b0,wmat,DtD,bspl,lam1,eps=eps, cv=cv)
  b1=ans1$bhat
  b2=ans2$bhat
  loss1=as.numeric(t(b1)%*%hmat%*%b1-2*sum(cvec*b1))
  loss2=as.numeric(t(b2)%*%hmat%*%b2-2*sum(cvec*b2))
  pen1=as.numeric(ans1$lam*n^(-1/7)*t(b1)%*%DtD%*%b1)
  pen2=as.numeric(ans2$lam*n^(-1/7)*t(b2)%*%DtD%*%b2)
  t1=as.numeric((ans1$crit-ans2$crit))
  #t2=as.numeric((ans1$crit-ans2$crit)/abs(ans1$crit))
  fhat2=round(bp%*%ans2$bhat,6)
  fhat1=pmax(round(bp%*%ans1$bhat,6),0)
  dfhat2=diff(fhat2)
  outtb=NULL
  if(sum(dfhat2>0)==0 |sum(dfhat2<0)==0){
    pvalue=2
  }else{
    md=max(which(dfhat2>0))
    if (!is.unsorted(fhat2[1:(md-1)]) ) {
      pvalue=2
    } else {
      if(!is.null(oracle_cdf)){
        cdf1 = oracle_cdf(yp*sd)
        cdf1 = cdf1 - cdf1[1]
        cdf1 = cdf1/tail(cdf1, 1)
      }else{
        if(is.null(lam0) || lam0 == ans1$lam){
          fhat0 = fhat1
        }else{
          ans0 = umfit(
            y, kn, amatl1, hmat, cvec,
            slopes, b0, wmat, DtD, bspl,
            lam = lam0,
            eps = eps,
            cv = FALSE
          )
          fhat0 = pmax(round(bp %*% ans0$bhat, 6), 0)
        }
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
      one_boot <- function(t) {
        #yb=sapply(1:n,function(o){u=runif(1);id=min(which(u<cdf1));alp=(cdf1[id]-u)/(cdf1[id]-cdf1[id-1]);alp*yp[id-1]+(1-alp)*yp[id]})
        u = runif(n)
        id = findInterval(u,cdf1) + 1
        id = pmax(2, pmin(id, length(cdf1)))
        alp = (cdf1[id]-u)/(cdf1[id]-cdf1[id-1])
        yb = alp*yp[id-1]+(1-alp)*yp[id]
        modet(yb,kn,amatl1,amatl2,hmat,slopes,b0,wmat,DtD,bspl,av1,bp,ans1$lam,ans2$lam,eps=eps)
      }
      if(parallel){
        outtb <- foreach(t=1:B,.combine='c') %dopar% {
          one_boot(t)
        }
      } else {
        outtb <- sapply(1:B, one_boot)
      }
      pvalue=sum(outtb>=t1)/B
    }
  }
  ### fhat2 correction
  fhat2 = bp%*%ans2$bhat
  #trapz <- function(x,y){sum(diff(x)*(head(y,-1)+tail(y,-1)))/2}
  #int_original <- trapz(yp,fhat2)
  #int_neg <- trapz(yp,pmin(fhat2,0))
  fhat2_corrected <- pmax(fhat2,0)
  int_corrected <- sum(diff(yp)*(head(fhat2_corrected,-1)+tail(fhat2_corrected,-1)))/2
  fhat2_corrected <- fhat2_corrected/int_corrected
  ans=new.env()
  ans$xp=yp*sd
  ans$yp=yp
  ans$fhat1=fhat1/sd
  ans$fhat2=fhat2_corrected/sd
  ans$statistic=t1
  ans$tb=outtb
  ans$pvalue=pvalue
  ans$lam1=ans1$lam
  ans$lam2=ans2$lam
  ans$kn=kn*sd
  ans$crit=c(ans1$crit,ans2$crit)
  ans$loss1=loss1
  ans$loss2=loss2
  ans$pen1=pen1
  ans$pen2=pen2
  ans$loss_diff=loss1-loss2
  ans$pen_diff=pen1-pen2
  ans
}
##############
umfit=function(y,kn,amatl1,hmat,cvec,slopes,b0,wmat,DtD,bspl,lam=NULL,eps,cv=cv){	
  n <- length(y)
  m = length(kn)+1
  ## cross validation
  if(cv | is.null(lam)){
    zvec=t(wmat)%*%(cvec-hmat%*%b0-0.1*n^(-1/7)*DtD%*%b0)
    qmat=t(wmat)%*%(hmat+0.1*n^(-1/7)*DtD)%*%wmat 
    #crit<-lapply(amatl1, function(x){ans <- quadprog::solve.QP(qmat,zvec,x[[1]],x[[2]]);ans$value})
    crit<-lapply(amatl1, function(x){ans <- quadprog::solve.QP(qmat,zvec,x$amatw,x$bvec);ans$value})
    amatw1 <- amatl1[[which.min(crit)]][[1]]
    bvec <- amatl1[[which.min(crit)]][[2]]
    ## number of folds
    L = 10
    lam_set = 10^(-5:6)
    fold_assignments <- sample(rep(1:L, length.out=n))
    crit_cv = NULL
    for( lamt in lam_set){
      err = rep(0,L)
      for (l in 1:L) {
        # train_data <- y[fold_assignments != l]
        # val_data   <- y[fold_assignments == l]
        bspl_train = bspl[fold_assignments != l,]
        bspl_val =  bspl[fold_assignments == l,]
        n_train = nrow(bspl_train)
        n_val   = nrow(bspl_val)
        cvec_train = colMeans(bspl_train)
        cvec_val = colMeans(bspl_val)
        zvec=t(wmat)%*%(cvec_train-hmat%*%b0-lamt*n_train^(-1/7)*DtD%*%b0)
        qmat=t(wmat)%*%(hmat+lamt*n_train^(-1/7)*DtD)%*%wmat 
        ans1=solve.QP(qmat,zvec,amatw1,bvec)
        alphahat1=ans1$solution
        bhat1=wmat%*%alphahat1+b0
        err[l]=t(bhat1)%*%hmat%*%bhat1-2*sum(cvec_val*bhat1)
      }
      crit_cv = c(crit_cv,mean(err))
    }
    lamt = lam_set[which.min(crit_cv)]
    zvec=t(wmat)%*%(cvec-hmat%*%b0-lamt*n^(-1/7)*DtD%*%b0)
    qmat=t(wmat)%*%(hmat+lamt*n^(-1/7)*DtD)%*%wmat 
    crit<-lapply(amatl1, function(x){ans <- quadprog::solve.QP(qmat,zvec,x$amatw,x$bvec);ans$value})
    amatw1 <- amatl1[[which.min(crit)]][[1]]
    bvec <- amatl1[[which.min(crit)]][[2]]
    ans1=solve.QP(qmat,zvec,amatw1,bvec)
    alphahat1=ans1$solution
    bhat1=wmat%*%alphahat1+b0
    cr1=t(bhat1)%*%(hmat+lamt*n^(-1/7)*DtD)%*%bhat1-2*sum(cvec*bhat1)
  }else{
    lamt=lam
    zvec=t(wmat)%*%(cvec-hmat%*%b0-lamt*n^(-1/7)*DtD%*%b0)
    qmat=t(wmat)%*%(hmat+lamt*n^(-1/7)*DtD)%*%wmat
    # crit <- lapply(seq_along(amatl1), function(k) {
    #   x <- amatl1[[k]]
    #   # Try solving the quadratic program for candidate k
    #   res <- tryCatch({
    #     ans <- quadprog::solve.QP(qmat, zvec, x$amatw, x$epsbvec)
    #     ans$value # Return objective function value if successful
    #   }, error = function(e) {
    #     # If constraints are inconsistent or solver fails, catch it here:
    #     if (grepl("constraints are inconsistent", e$message)) {
    #       # Optional: message(sprintf("Note: k = %d is infeasible (boundary constraint conflict).", k))
    #     } else {
    #       message(sprintf("Unexpected error at k = %d: %s", k, e$message))
    #     }
    #     return(NA) # Return NA for infeasible/inconsistent k
    #   })
    #   return(res)
    # })
    
    crit<-lapply(amatl1, function(x){ans <- quadprog::solve.QP(qmat,zvec,x$amatw,x$bvec);ans$value})
    amatw1 <- amatl1[[which.min(crit)]][[1]]
    bvec <- amatl1[[which.min(crit)]][[2]]
    ans1=solve.QP(qmat,zvec,amatw1,bvec)
    alphahat1=ans1$solution
    bhat1=wmat%*%alphahat1+b0
    cr1=t(bhat1)%*%(hmat+lamt*n^(-1/7)*DtD)%*%bhat1-2*sum(cvec*bhat1)
  }
  
  ans1=new.env()
  ans1$bhat=bhat1
  ans1$lam=lamt
  ans1$crit=cr1
  ans1
}
############################################################################
bmfit=function(y,kn,amatl2,hmat,cvec,slopes,b0,wmat,DtD,bspl,lam=NULL,cv=cv){
  n = length(y)
  m = dim(slopes)[2]
  if(cv | is.null(lam)){
    zvec=t(wmat)%*%(cvec-hmat%*%b0-0.1*n^(-1/7)*DtD%*%b0)
    qmat=t(wmat)%*%(hmat+0.1*n^(-1/7)*DtD)%*%wmat 
    crit<-lapply(amatl2, function(x){ans <- quadprog::solve.QP(qmat,zvec,x$amatw,x$bvec);ans$value})
    amatw2 <- amatl2[[which.min(crit)]][[1]]
    bvec <- amatl2[[which.min(crit)]][[2]]
    L = 10
    lam_set = 10^(-5:6)
    fold_assignments <- sample(rep(1:L, length.out=n))
    crit_cv = NULL
    for( lamt in lam_set){
      err = rep(0,L)
      for (l in 1:L) {
        # train_data <- y[fold_assignments != l]
        # val_data   <- y[fold_assignments == l]
        bspl_train = bspl[fold_assignments != l,]
        bspl_val =  bspl[fold_assignments == l,]
        n_train = nrow(bspl_train)
        n_val   = nrow(bspl_val)
        cvec_train = colMeans(bspl_train)
        cvec_val = colMeans(bspl_val)
        zvec=t(wmat)%*%(cvec_train-hmat%*%b0-lamt*n_train^(-1/7)*DtD%*%b0)
        qmat=t(wmat)%*%(hmat+lamt*n_train^(-1/7)*DtD)%*%wmat 
        ans2=solve.QP(qmat,zvec,amatw2,bvec)
        alphahat2=ans2$solution
        bhat2=wmat%*%alphahat2+b0
        err[l]=t(bhat2)%*%hmat%*%bhat2-2*sum(cvec_val*bhat2)
      }
      crit_cv = c(crit_cv,mean(err))
    }
    lamt = lam_set[which.min(crit_cv)]
    zvec=t(wmat)%*%(cvec-hmat%*%b0-lamt*n^(-1/7)*DtD%*%b0)
    qmat=t(wmat)%*%(hmat+lamt*n^(-1/7)*DtD)%*%wmat 
    crit<-lapply(amatl2, function(x){ans <- quadprog::solve.QP(qmat,zvec,x$amatw,x$bvec);ans$value})
    amatw2 <- amatl2[[which.min(crit)]][[1]]
    bvec <- amatl2[[which.min(crit)]][[2]]
    ans2=solve.QP(qmat,zvec,amatw2,bvec)
    alphahat2=ans2$solution
    bhat2=wmat%*%alphahat2+b0
    cr2=t(bhat2)%*%(hmat+lamt*n^(-1/7)*DtD)%*%bhat2-2*sum(cvec*bhat2)
  }else{
    lamt=lam
    zvec=t(wmat)%*%(cvec-hmat%*%b0-lamt*n^(-1/7)*DtD%*%b0)
    qmat=t(wmat)%*%(hmat+lamt*n^(-1/7)*DtD)%*%wmat 
    crit<-lapply(amatl2, function(x){ans <- quadprog::solve.QP(qmat,zvec,x$amatw,x$bvec);ans$value})
    amatw2 <- amatl2[[which.min(crit)]][[1]]
    bvec <- amatl2[[which.min(crit)]][[2]]
    ans2=solve.QP(qmat,zvec,amatw2,bvec)
    alphahat2=ans2$solution
    bhat2=wmat%*%alphahat2+b0
    cr2=t(bhat2)%*%(hmat+lamt*n^(-1/7)*DtD)%*%bhat2-2*sum(cvec*bhat2)
  }
  
  ans2=new.env()
  ans2$bhat=bhat2
  ans2$lam=lamt
  ans2$crit=cr2
  ans2
}
##################################
modet <- function(yb,kn,amatl1,amatl2,hmat,slopes,b0,wmat,DtD,bspl,av1,bp,lam1,lam2,eps){
  n=length(yb)
  m=dim(slopes)[2]
  nknots=length(kn) 
  s1=min(kn)
  s2=max(kn)
  bb=bSpline(yb,degree=2,knots=kn[2:(nknots-1)],Boundary.knots=c(s1,s2),intercept=TRUE)
  m=dim(bb)[2]
  for(i in 1:m){bb[,i]=bb[,i]/av1[i]}
  cb=colMeans(bb)
  fit1=umfit(yb,kn,amatl1,hmat,cb,slopes,b0,wmat,DtD,bspl,lam1,eps=eps, cv=FALSE)
  fit2=bmfit(yb,kn,amatl2,hmat,cb,slopes,b0,wmat,DtD,bspl,lam2, cv=FALSE)
  fhat2=round(bp%*%fit2$bhat,10)
  dfhat2=diff(fhat2)
  if(sum(dfhat2>0)==0 |sum(dfhat2<0)==0){
    return (-1e+3)
  }else{md=max(which(dfhat2>0))
  if (!is.unsorted(fhat2[1:(md-1)]) ){
    return (-1e+3)
  }else{return(as.numeric(fit1$crit-fit2$crit))}
  }
}

###### examples ##############
###### two fixed lambda ######
n = 100
x = benchden::rberdev(n, dnum=23)
ans=bmodetest(x,B=400,lam1=.1,lam2=10,cv=FALSE,parallel = TRUE)
hist(x,xlim = range(ans$xp),ylim=c(0,max(ans$fhat1,ans$fhat2,dberdev(ans$xp,dnum=23))),freq=FALSE,breaks=30)
lines(ans$xp,ans$fhat1,col=2)
lines(ans$xp,ans$fhat2,col=3)
lines(ans$xp,dberdev(ans$xp,dnum=23),lty=2)
rug(ans$kn)
c(ans$lam1,ans$lam2)
ans$pvalue

######### cross validation for unimodal and bimodal fit ########
n = 100
x = benchden::rberdev(n, dnum=23)
ans=bmodetest(x,B=100,parallel = TRUE)
hist(x,xlim = range(ans$xp),ylim=c(0,max(ans$fhat1,ans$fhat2,dberdev(ans$xp,dnum=23))),freq=FALSE,breaks=30)
lines(ans$xp,ans$fhat1,col=2)
lines(ans$xp,ans$fhat2,col=3)
lines(ans$xp,dberdev(ans$xp,dnum=23),lty=2)
rug(ans$kn)
c(ans$lam1,ans$lam2)
ans$pvalue


