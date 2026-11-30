#'@export
## Factors are assumed to be ordered: estimated, single-trait, error.
## n_est_fixed is the number of estimated factors with F fixed (from F_init with fix_F/freeze_F);
## all other fixed factors are single-trait or error factors.
gfa_wrapup <- function(fit, method, scale = NULL,
                       n_single = 0,
                       n_est_fixed = 0,
                       nullcheck = FALSE){

  fix_ix <- my_flash_get_fixed_idx(fit)
  if(!is.null(fix_ix$loadings)){
    stop("Something is wrong. Loadings are fixed.")
  }
  ntotal <- fit$n_factors
  n_est <- ntotal - length(fix_ix$factors) + n_est_fixed
  n_error <- ntotal - n_est - n_single

  if(nullcheck){
    fit <- gfa_nullcheck(fit, num_single_fixed = n_single, num_error_fixed =n_error)
    n_single <- fit$n_single
    n_est <- fit$n_est
    n_error <- fit$n_error
    ntotal <- n_est + n_single + n_error
    fit <- fit$fit
  }


  F_hat_est <- fit$F_pm
  L_hat_est <- fit$L_pm

  if(!is.null(scale)){
    F_hat_est <- F_hat_est/scale
  }

  row_scale <- sqrt(colSums(F_hat_est^2))
  F_hat_est <- t(t(F_hat_est)/row_scale)
  L_hat_est <- t(t(L_hat_est)*row_scale)


  if(n_est > 0){
    est_ix <- 1:n_est
    F_hat <- F_hat_est[, est_ix, drop = FALSE]
    L_hat <- L_hat_est[, est_ix, drop = FALSE]
  }else{
    F_hat <- NULL
    L_hat <- NULL
  }
  if(n_single > 0){
    single_ix <- n_est + (1:n_single)
    F_hat_single <- F_hat_est[, single_ix, drop = FALSE]
  }else{
    single_ix <- c()
    F_hat_single <- NULL
  }
  if(n_error > 0){
    error_ix <- n_est + n_single + (1:n_error)
  }else{
    error_ix <- c()
  }

  ret <- list(fit=fit,
              method = method,
              L_hat = L_hat,
              F_hat = F_hat,
              F_hat_single = F_hat_single,
              num_single = length(single_ix),
              error_ix = error_ix,
              scale = scale)
  if(!is.null(F_hat) && ncol(F_hat) > 0){
    ret$gfa_pve <- pve2(ret, error_ix)
  }
  return(ret)
}

#'@title Backfit an existing GFA fit for more iterations
#'@param gfa_fit A GFA fit produced by gfa_fit (or gfa_rebackfit).
#'@param params List of parameters. Defaults to the parameters used for gfa_fit.
#'@param single_check If TRUE, check for new single-trait factors after backfitting and add
#'single-trait factors for any traits that do not have one, as in gfa_fit.
#'@details Useful when gfa_fit stopped because it reached the maximum number of iterations. Existing
#'single-trait, error, and fixed (F_init with fix_F/freeze_F) factors keep their roles, and the same
#'wrap-up steps as gfa_fit are run after backfitting.
#'@return A GFA fit object.
#'@export
gfa_rebackfit <- function(gfa_fit, params = gfa_fit$params, single_check = TRUE){
  method <- gfa_fit$method
  scale <- gfa_fit$scale
  fit <- gfa_fit$fit
  if(is.null(method)) method <- fit$method

  ## Roles of existing factors (ordered estimated, single-trait, error). A fit that stopped at
  ## max_iter has not been wrapped up, so it has no single-trait factors and its fixed factors
  ## other than F_init factors are error factors.
  wrapped <- !is.null(gfa_fit$error_ix) | !is.null(gfa_fit$num_single)
  n_est_fixed <- if(is.null(gfa_fit$num_est_fixed)) 0 else gfa_fit$num_est_fixed
  if(n_est_fixed > 0){
    F_fixed <- fit$F_pm[, seq_len(n_est_fixed), drop = FALSE]
  }else{
    F_fixed <- NULL
  }
  if(wrapped){
    n_single <- gfa_fit$num_single
    n_error <- length(gfa_fit$error_ix)
  }else{
    n_single <- 0
    n_error <- NULL
  }

  fit <- flash_backfit(fit, maxiter = params$max_iter,
                       extrapolate = params$extrapolate)
  fit$method <- method
  if(is.null(fit$flash_fit$maxiter.reached)){
    ret <- gfa_postfit(fit, method = method, scale = scale, params = params,
                       single_check = single_check, F_fixed = F_fixed,
                       n_single = n_single, n_error = n_error)
  }else{
    ret <- list(fit = fit,
                method = method,
                params = params,
                scale = scale,
                num_single = gfa_fit$num_single,
                error_ix = gfa_fit$error_ix,
                num_est_fixed = gfa_fit$num_est_fixed)
  }
  ret$R <- gfa_fit$R
  return(ret)
}

### Scale notes:
## Standardized Effect model
## Bhatstd = L F^T + E
## Zhat = Bhatstd*diag(sqrt(N)) = L ( diag(sqrt(N)) F)^T + E
## So we have estimated F_hat_est = diag(sqrt(N)) F
## To retrieve F, F_hat = F_hat_est/sqrt(N)
## scale = sqrt(N)


