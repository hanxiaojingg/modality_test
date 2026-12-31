# Uniform additive error on [-h, h]. All inputs use the original data units.
# lam is the raw unimodal lambda; NULL selects it by CV. C sets lam2/lam1.
# parallel=TRUE uses an already registered foreach backend, if available.
deconmodetest <- function(y, h, lower = NULL, upper = NULL, B = 500L,
                          lam = NULL, eps = 1, parallel = TRUE,
                          C = 0.1, epsrate = 2/7, lamrate = 5/9,
                          lam_grid = 10^(-3:3), folds = NULL, ngrid = 4001L) {
  started <- Sys.time()
  scalar <- function(a) is.numeric(a) && length(a) == 1L && is.finite(a)
  stopifnot(is.numeric(y), all(is.finite(y)), length(y) >= 10L,
            scalar(h), h > 0, scalar(B), B >= 1, B == floor(B),
            scalar(ngrid), ngrid >= 3, ngrid == floor(ngrid),
            scalar(C), C > 0, scalar(eps), eps >= 0,
            scalar(epsrate), scalar(lamrate),
            is.null(lam) || (scalar(lam) && lam >= 0),
            is.numeric(lam_grid), length(lam_grid) > 0,
            all(is.finite(lam_grid)), all(lam_grid >= 0),
            is.null(lower) || scalar(lower), is.null(upper) || scalar(upper))
  if (!requireNamespace("quadprog", quietly = TRUE)) stop("Install quadprog first.")
  n <- length(y)
  sy <- stats::sd(y)
  if (!is.finite(sy) || sy <= 0) stop("The observed sample needs positive SD.")
  # Keep the original order so a user-supplied fold vector stays aligned with y.
  y <- y / sy
  h <- h / sy
  ys <- sort(y)
  lo <- if (is.null(lower)) ys[1] - max(diff(head(ys, 6))) else lower / sy
  hi <- if (is.null(upper)) ys[n] + max(diff(tail(ys, 6))) else upper / sy
  if (hi <= lo || min(y) < lo-h || max(y) > hi+h)
    stop("Check latent bounds: observed y must lie in [lower-h, upper+h].")

  # Original target spacing. The general convolution also works with exact bounds.
  ell <- max(round(12*n^(1/9)*h/(hi-lo)), 2)
  target <- h / ell
  intervals <- ceiling((hi-lo)/target)
  pad <- intervals*target - (hi-lo)
  if (is.null(lower) && is.null(upper)) {
    lo <- lo-pad/2
    hi <- hi+pad/2
  } else if (is.null(lower)) {
    lo <- lo-pad
  } else if (is.null(upper)) {
    hi <- hi+pad
  }
  tk <- seq(lo, hi, length.out = intervals+1)
  d <- tk[2]-tk[1]
  m <- length(tk)-3L
  if (m < 7) stop("Too few knot intervals for the interior mode search.")
  starts <- tk[seq_len(m)]
  # Latent basis as a function of t=(x-start)/d, and its unit-spacing primitive.
  basis <- function(t) {
    v <- t*0
    j <- t > 0 & t < 1
    v[j] <- 2*t[j]^2/3
    j <- t >= 1 & t <= 2
    v[j] <- 1-4*(t[j]-1.5)^2/3
    j <- t > 2 & t < 3
    v[j] <- 2*(3-t[j])^2/3
    v
  }
  primitive <- function(t) {
    v <- t*0
    j <- t > 0 & t < 1
    v[j] <- 2*t[j]^3/9
    j <- t >= 1 & t <= 2
    z <- t[j]-1.5
    v[j] <- 2/3 + z - 4*z^3/9
    j <- t > 2 & t < 3
    v[j] <- 4/3-2*(3-t[j])^3/9
    v[t >= 3] <- 4/3
    v
  }
  G <- function(x) {
    t <- outer(x, starts, "-")/d
    d/(2*h)*(primitive(t+h/d)-primitive(t-h/d))
  }

  # Four Gauss points integrate products of piecewise cubics exactly on each span.
  breaks <- sort(unique(c(tk-h, tk+h)))
  widths <- diff(breaks)
  mid <- head(breaks, -1L) + widths/2
  nodes <- c(-0.861136311594053, -0.339981043584856,
              0.339981043584856, 0.861136311594053)
  weights <- c(0.347854845137454, 0.652145154862546,
               0.652145154862546, 0.347854845137454)
  gx <- as.vector(outer(widths/2, nodes) + mid)
  gw <- as.vector(outer(widths/2, weights))
  H <- crossprod(G(gx)*sqrt(gw))
  Gy <- G(y)
  cy <- colMeans(Gy)
  ii <- seq_len(m)
  W <- diff(diag(m)) # Each row is (-1,1) on adjacent coefficients.
  W <- t(W)
  b0 <- rep(3/(4*m*d), m)
  slope <- height <- matrix(0, m+1L, m)
  slope[cbind(ii,ii)] <- 1
  slope[cbind(ii+1L,ii)] <- -1
  height[cbind(ii,ii)] <- height[cbind(ii+1L,ii)] <- 2/3
  D <- slope*3
  jj <- seq_len(m-1L)
  D[cbind(jj,jj+1L)] <- -1
  D[cbind(jj+2L,jj)] <- 1
  P <- crossprod(D*(4/3)*sqrt(d))
  slope <- slope*(4/(3*d))
  edge <- diag(m)[c(1,m), , drop = FALSE]
  constraint <- function(A) list(A = t(A %*% W), b = -drop(A %*% b0))
  q <- quantile(y, c(.15,.85), names = FALSE)
  left <- findInterval(q[1], tk)
  right <- sum(tk < q[2])+1L
  first <- max(left,4L)
  last <- min(right,m-1L)
  if (first > last) stop("Empty unimodal search region.")
  eps_actual <- eps*n^(-epsrate)
  ucons <- lapply(seq.int(first,last), function(i) {
    rows <- seq_len(m+1L)
    A <- slope * ifelse(rows <= i, 1, -1)
    away <- rows <= i-2L | rows >= i+3L
    A[away,] <- A[away,,drop=FALSE] - eps_actual*height[away,,drop=FALSE]
    constraint(rbind(A,edge))
  })
  first <- max(left,3L)
  last <- min(right,m)
  if (last-first < 5L) {
    first <- max(3L,first-1L)
    last <- min(m,last+1L)
  }
  if (last-first < 4L) stop("Too few candidate intervals for a bimodal fit.")
  # Store only valid triplets, without a choose(m,3)-sized scratch matrix.
  bcons <- list()
  for (i in seq.int(first,last-4L)) for (j in seq.int(i+2L,last-2L)) {
    for (k in seq.int(j+2L,last)) {
      rows <- seq_len(m+1L)
      A <- slope * ifelse((rows>i & rows<=j) | rows>=k, -1, 1)
      bcons[[length(bcons)+1L]] <- constraint(rbind(A,height[c(j,j+1L),],edge))
    }
  }
  # Reuse the inverse Cholesky factor across shapes and bootstrap samples.
  prepare <- function(lambda, size) {
    M <- H + lambda*size^(-lamrate)*P
    list(Rinv=backsolve(chol(crossprod(W,M %*% W)),diag(m-1L)),
         shift=drop(M %*% b0), M=M)
  }
  fit <- function(cvec, prep, shapes) {
    rhs <- drop(crossprod(W,cvec-prep$shift))
    best <- Inf
    for (j in seq_along(shapes)) {
      sh <- shapes[[j]]
      sol <- quadprog::solve.QP(prep$Rinv,rhs,sh$A,sh$b,factorized=TRUE)
      if (sol$value < best) {
        best <- sol$value
        index <- j
        beta <- b0 + drop(W %*% sol$solution)
      }
    }
    list(b=beta,index=index,crit=sum(beta*(prep$M %*% beta))-2*sum(cvec*beta))
  }
  cv <- NULL
  if (is.null(lam)) {
    if (is.null(folds)) folds <- sample(rep(seq_len(10L),length.out=n))
    stopifnot(length(folds)==n, !anyNA(folds), length(unique(folds))>=2L)
    idx <- split(seq_len(n),folds)
    val <- lapply(idx,function(i) colMeans(Gy[i,,drop=FALSE]))
    nt <- n-lengths(idx)
    train <- Map(function(v,k) (n*cy-(n-k)*v)/k,val,nt)
    pilot <- fit(cy,prepare(0.1,n),ucons)
    shape <- ucons[pilot$index]
    score <- vapply(lam_grid,function(candidate) {
      sizes <- unique(nt)
      preps <- lapply(sizes,function(k) prepare(candidate,k))
      mean(vapply(seq_along(idx),function(j) {
        b <- fit(train[[j]],preps[[match(nt[j],sizes)]],shape)$b
        sum(b*(H %*% b))-2*sum(val[[j]]*b)
      },numeric(1)))
    },numeric(1))
    cv <- data.frame(lambda=lam_grid,cv=score)
    lam <- lam_grid[which.min(score)]
  }
  lam2 <- C*lam
  p1 <- prepare(lam,n)
  p2 <- prepare(lam2,n)
  fits <- function(cvec) {
    f1 <- fit(cvec,p1,ucons)
    f2 <- fit(cvec,p2,bcons)
    # Derivative is linear between knots. Detect a decline followed by a rise.
    s <- drop(slope %*% f2$b)
    tol <- 1e-9*max(1,max(abs(s)))
    down <- which(s < -tol)
    two <- length(down)>0 && any(which(s > tol)>down[1])
    list(f1=f1,f2=f2,two=two,stat=f1$crit-f2$crit)
  }
  obs <- fits(cy)
  yp <- seq(lo-h,hi+h,length.out=ngrid)
  delta <- basis(outer(yp,starts,"-")/d)
  gamma <- G(yp)
  # Exact latent CDF at inverse-sampling grid nodes. Add knots to resolve small spans.
  grid <- sort(unique(c(seq(lo,hi,length.out=ngrid),tk)))
  cdf <- drop(d*primitive(outer(grid,starts,"-")/d) %*% obs$f1$b)
  if (any(diff(cdf) < -1e-9) || abs(tail(cdf,1)-1)>1e-7)
    stop("Invalid fitted null CDF. Check normalization and constraints.")
  cdf <- cummax(pmin(1,pmax(0,cdf)))
  cdf[c(1,length(cdf))] <- c(0,1)
  sample_null <- function() {
    u <- runif(n)
    i <- findInterval(u,cdf,all.inside=TRUE)
    grid[i]+diff(grid)[i]*(u-cdf[i])/diff(cdf)[i] + runif(n,-h,h)
  }
  tb <- numeric()
  pv <- 1
  if (obs$two) {
    # Drawing on the master gives identical draws for serial and parallel runs.
    boot_y <- replicate(B,sample_null(),simplify=FALSE)
    boot_stat <- function(z) {
      f <- fits(colMeans(G(z)))
      if (f$two) f$stat else -Inf
    }
    if (parallel && requireNamespace("foreach",quietly=TRUE) &&
        foreach::getDoParWorkers()>1L) {
      '%dopar%' <- foreach::'%dopar%'
      tb <- foreach::foreach(z=boot_y,.combine=c,.packages="quadprog") %dopar% boot_stat(z)
    } else {
      tb <- vapply(boot_y,boot_stat,numeric(1))
    }
    pv <- mean(tb >= obs$stat)
  }
  list(yp=yp*sy,kn=tk*sy,fhat1=drop(delta %*% obs$f1$b)/sy,
       fhat2=drop(delta %*% obs$f2$b)/sy,ghat1=drop(gamma %*% obs$f1$b)/sy,
       ghat2=drop(gamma %*% obs$f2$b)/sy,lam=lam2,lam0=lam,lam1=lam,lam2=lam2,
       weights=c(unimodal=lam,bimodal=lam2)*n^(-lamrate),eps_actual=eps_actual,
       crit=c(unimodal=obs$f1$crit,bimodal=obs$f2$crit),cv=cv,
       statistic=obs$stat,tb=tb,pvalue=pv,two_modes=obs$two,
       elapsed=difftime(Sys.time(),started,units="secs"))
}


set.seed(2027)
start_time <- Sys.time()

n <- 400
h <- 0.5
mu <- ifelse(runif(n) < 0.5, 0, 4)
x <- rnorm(n, mean = mu, sd = 1)
y <- x + runif(n, -h, h)

ans <- deconmodetest(y, h = h, B = 400, parallel = TRUE)

#print(ans$cv)
print(c(lambda1 = ans$lam1, lambda2 = ans$lam2,
        statistic = ans$statistic, pvalue = ans$pvalue))
print(Sys.time() - start_time)

grid <- ans$yp
f_true <- (dnorm(grid) + dnorm(grid, 4)) / 2
g_true <- (pnorm(grid + h) - pnorm(grid - h) +
             pnorm(grid + h, 4) - pnorm(grid - h, 4)) / (4 * h)

old_par <- par(mfrow = c(1, 2))
matplot(grid, cbind(f_true, ans$fhat1, ans$fhat2),
        type = "l", lty = 1:3, col = c("black", "blue", "red"),
        xlab = "x", ylab = "Density", main = "Latent density")
legend("topright", c("True", "Unimodal", "Bimodal"),
       col = c("black", "blue", "red"), lty = 1:3, bty = "n")

matplot(grid, cbind(g_true, ans$ghat1, ans$ghat2),
        type = "l", lty = 1:3, col = c("black", "blue", "red"),
        xlab = "y", ylab = "Density", main = "Observed density")
par(old_par)