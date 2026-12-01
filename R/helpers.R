
gfa_set_data <- function(Y, scale, R = NULL, params = NULL){
  if(!inherits(Y, "matrix")){
    stop("Data must have class matrix.\n")
  }

  dat <- list(n = nrow(Y), p = ncol(Y))
  R <- check_R(R, dat$p, params)

  stopifnot(inherits(scale, "numeric"))
  if(!length(scale) == dat$p){
      stop(paste0("Length of ", deparse(substitute(scale)), " does not match number of columns of data."))
  }

  dat$Y <- Y
  dat$scale <- scale
  dat$S <- 1

  if(!is.null(R)){
    dat$R <- R
  }
  dat$params <- params
  return(dat)
}

## jean notes on scale:
## if Y is z-scores, then we estimate F on z-score scale
## and then convert back by dividing each column of F by sqrt(N)
## For binary traits, we need to divide each column of F by
## sqrt(N*P*(1-P))/C(K) where P = N_case/N and
## C(K) = K*(1-K)/dnorm(qnorm(K, lower.tail = F))
## and K = population prevalence.
binary_const <- function(N, N_case, pop_prev){
  if(any(is.na(N))){
    stop("Illegal missing values in N")
  }
  if(any(is.na(N_case))){
    stop("Illegal missing values in N_case")
  }
  if(any(is.na(pop_prev))){
    stop("Illegal missing values in pop_prev")
  }
  P <- N_case/N
  if(!all(P < 1)){
    stop("Some of N_case are bigger than N\n")
  }
  const <- sqrt(N*P*(1-P))*dnorm(qnorm(pop_prev, lower.tail = TRUE))/(pop_prev*(1-pop_prev))
  return(const)
}


## The scale object will always contain the vector we
## need to divide cols of F by to get to standardized trait scale/liability scale.
## If S is provided, find the scale by looking at ratios of sds
## sp/s1 \approx sqrt(N_1)sqrt(Var Y_p)/sqrt(N_p)*sqrt(Var Y_1) for continuous trait or
## sp/s1 \approx sqrt(N_1)/sqrt(N_p*P_p*(1-P_p)) for p binary 1 cont
## sp/s1 \qpprox sqrt(N_)
## We fit with z-scores and use scale
## (1, sqrt(N2)/sqrt(N1), ...) \approx (1, median(s1)/median(s2), ...)
## Adjustment for binary traits is done in gfa_fit
get_scale_from_S <- function(S){
  if(ncol(S) == 1) return(1)
  scale <- apply(S[,-1, drop = FALSE], 2, function(s){
    median(S[,1]/s) ## relative to sample size
  })
  scale <- c(1, scale)
  #variant_scale <- apply( t(t(S)/trait_scale)  , 1, median)
  return(scale)
}

check_R <- function(R, p, params, tol = 1e-8){
  if(is.null(R)) return(R)
  if(!Matrix::isSymmetric(R)){
    stop(paste0(deparse(substitute(R)), " must be symmetric.\n"))
  }
  if(!ncol(R) == p){
    stop("Dimension of R not compatible with data.")
  }
  if(!all(abs(diag(R)-1) < tol)){
    #stop(paste0(deparse(substitute(R)), " should be a correlation matrix."))
    warning("R has values different from 1 on the diagonal. This is ok.")
  }

  vals <- eigen(R, only.values = TRUE)$values
  if(!all(vals >= -1*tol)){
    stop(paste0(deparse(substitute(R)), " is not positive definite. Project to the nearest well conditioned ",
                "positive definite matrix using Matrix::nearPD(.., posd.tol = 1/condnum).\n"))
  }
  if(max(vals)/min(vals) > params$cond_num){

    stop( paste0(deparse(substitute(R)), " is illconditioned with condition number", max(vals)/min(vals),
                 " and maximum allowable condition number ", params$cond_num,
                 ". Either project to nearest well conditioned matrix using Matrix::nearPD(.., posd.tol = 1/condnum) or choose a larger maximum condition
         number using params = list(cond_num = x)."))
  }

  v <- sum((vals - min(vals))^2)/sum(vals^2)
  if(v < params$lr_zero_thresh){
    message("R appears to be the identity or very close to the identity, so I am leaving it out.")
    return(NULL)
  }

  return(R)
}

check_args_znbs <- function(is_null_Z, is_null_N, is_null_B, is_null_S){
  if(!sum(is_null_Z, is_null_B) == 1){
    stop("Please supply exactly one of Z_hat and B_hat")
  }
  if(!is_null_B & is_null_S){
    stop("If B_hat is supplied, S must also be supplied.")
  }
  if(!is_null_Z & !is_null_S){
    stop("If Z_hat is supplied do not supply S")
  }
  if(!is_null_B & !is_null_N){
    stop("N is not needed if B_hat is supplied")
  }
  if(!is_null_Z & is_null_N){
    warning("Assuming equal sample sizes (factors will be returned on z-score scale.")
  }
}

my_flash_get_fixed_idx <- function(fl){
  if(!inherits(fl, "flash")){
    stop("fl should have class flash.\n")
  }

  fix_dim <- fl[["flash_fit"]][["fix.dim"]]
  fix_idx <- fl[["flash_fit"]][["fix.idx"]]

  if(length(fix_dim) == 0){
    return(list("factors" = NULL,
                "loadings" = NULL))
  }

  idx_length <- sapply(fix_idx, length)
  if(all(idx_length == 0)){
    return(list("factors" = NULL,
         "loadings" = NULL))
  }
  fixed1 <- sapply(fix_dim, function(x){
    if(is.null(x)) return(FALSE)
    if(x == 1) return(TRUE)
    return(FALSE)})
  fixed_ix1 <- which(fixed1 == TRUE & idx_length > 0)
  if(length(fixed_ix1) == 0){
    fixed_ix1 <- NULL
  }
  fixed2 <- sapply(fix_dim, function(x){
    if(is.null(x)) return(FALSE)
    if(x == 2) return(TRUE)
    return(FALSE)})
  fixed_ix2 <- which(fixed2 == TRUE & idx_length > 0)
  if(length(fixed_ix2) == 0){
    fixed_ix2 <- NULL
  }


  return(list("factors" = fixed_ix2,
              "loadings" = fixed_ix1))
}


## Indices of factors whose F is fixed at a column of F_init (supplied with fix_F or freeze_F).
## These are estimated (multi-trait) factors, unlike the other fixed factors
## (single-trait and error factors). Columns are matched up to scale.
get_fixed_init_idx <- function(fit, F_init, fix_F){
  if(is.null(F_init) || !fix_F) return(integer(0))
  fix_ix <- my_flash_get_fixed_idx(fit)$factors
  if(length(fix_ix) == 0) return(integer(0))
  A <- norm_cols(fit$F_pm[, fix_ix, drop = FALSE])$A
  B <- norm_cols(F_init)$A
  is_init <- rowSums(abs(crossprod(A, B)) > 1 - 1e-8) > 0
  return(fix_ix[is_init])
}

## flash_factors_reorder (flashier 1.0.60) drops the "lowrank" class from EF and EF2,
## which makes a later flash_backfit fail ("non-numeric argument to binary operator").
## Reorder and restore the class.
gfa_factors_reorder <- function(fit, kset){
  fit <- flash_factors_reorder(fit, kset)
  for(nm in c("EF", "EF2")){
    if(!inherits(fit$flash_fit[[nm]], "lowrank")){
      class(fit$flash_fit[[nm]]) <- c("lowrank", class(fit$flash_fit[[nm]]))
    }
  }
  return(fit)
}

## Apply fun to each element of index_list (the full data and each deleted jackknife block) and
## column-bind the results. Uses forked processes via parallel::mclapply when ncores > 1
## (on Windows mclapply only supports ncores = 1, so it runs serially there).
jackknife_apply <- function(index_list, ncores, fun){
  if(ncores > 1 && .Platform$OS.type != "windows"){
    res <- parallel::mclapply(index_list, fun, mc.cores = ncores)
    err <- vapply(res, inherits, logical(1), what = "try-error")
    if(any(err)) stop(res[[which(err)[1]]])
  }else{
    res <- lapply(index_list, fun)
  }
  do.call(cbind, res)
}
