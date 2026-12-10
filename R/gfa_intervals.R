#'@title GFA Credible Intervals
#'@description Compute credible intervals for various estimated parameters.
#'@param gfa_fit An object output by gfa_fit.
#'@param nsamp Number of posterior samples.
#'@param level Level for credible intervals (e.g. 0.05 results in 95\% credible intervals).
#'@param type A vector including some or all elements "pve", "F", or "L", see details.
#'@param variant_ix Optional list of indices if type includes "L".
#'@details
#'This function will compute credible intervals for the PVE matrix, F, or L depending on the
#'choice in "type". The returned object will include <type>\_lower and <type>\_upper for
#'each element in type. Intervals for F and L are for the multi-trait factors.
#'For "pve", the returned object also includes pve_single_lower and pve_single_upper (traits by
#'single-trait factors, matching F_hat_single) and pve_theta_lower and pve_theta_upper (one value per
#'trait), matching the elements of gfa_pve.
#'
#'Please note that computing credible intervals for all elements of L can be very
#'time consuming, since L is typically very large. Your needs may be better served
#'by computing frequentist estimates and p-values for L using gfa_loadings_gls().
#'
#'@export
gfa_credints <- function(gfa_fit,
                         nsamp = 500,
                         level = 0.05,
                         type = c( "pve","F", "L"),
                         variant_ix = NULL){
  samps <- gfa_fit$fit$sampler(n = nsamp)
  plower <- level/2
  pupper <- 1-plower

  n <- nrow(samps[[1]]$L)
  p <- nrow(samps[[1]]$F)
  k <- ncol(samps[[1]]$L)

  # Put samples on same scale as L_hat and F_hat
  F_orig <- gfa_fit$fit$F_pm
  col_scale <- gfa_fit$scale
  row_scale <- sqrt(colSums((F_orig/col_scale)^2))

  samps <- lapply(samps, function(s){
    s$L <- t(t(s$L)*row_scale)
    s$F <- t(t(s$F/col_scale)/row_scale)
    return(s)
  })

  ## multi-trait factors come first (including any with F fixed at F_init),
  ## followed by single-trait and error factors
  n_single <- if(is.null(gfa_fit$num_single)) 0 else gfa_fit$num_single
  est_ix <- seq_len(k - n_single - length(gfa_fit$error_ix))

  ret <- list()
  if("F" %in% type){
    message("Computing intervals for F\n")

    F_ci <- purrr::map(samps, "F") %>%
            simplify2array() %>%
            apply(., 1:2, quantile, prob = c(plower, pupper))

    ret$F_lower <- F_ci[1,, est_ix]
    ret$F_upper <- F_ci[2,,est_ix]
  }
  if("L" %in% type){
    message("Computing intervals for L\n")
    warning("Computing credible intervals for L may take some time if L is large.\n")
    if(!is.null(variant_ix)){
      Ls <- purrr::map(samps, function(s){
        s$L[variant_ix,]
      })
      L_ci <- Ls %>%
        simplify2array() %>%
        apply(., 1:2, quantile, prob = c(plower, pupper))
    }else{
      L_ci <- purrr::map(samps, "L") %>%
              simplify2array() %>%
              apply(., 1:2, quantile, prob = c(plower, pupper))
    }
    ret$L_lower <- L_ci[1,, est_ix]
    ret$L_upper <- L_ci[2,,est_ix]
  }
  if("pve" %in% type){
    message("Computing intervals for pve\n")
    pve <- lapply(samps, function(s){
      pve_from_sample(gfa_fit, s)
    })
    ## traits x factors matrices of quantiles across samples
    ci_mat <- function(mats){
      arr <- simplify2array(mats)
      if(length(dim(arr)) == 2) arr <- array(arr, dim = c(nrow(arr), 1, ncol(arr)))
      lower <- upper <- matrix(NA_real_, nrow = dim(arr)[1], ncol = dim(arr)[2])
      if(dim(arr)[2] > 0){
        lower[] <- apply(arr, 1:2, quantile, prob = plower)
        upper[] <- apply(arr, 1:2, quantile, prob = pupper)
      }
      list(lower = lower, upper = upper)
    }
    for(nm in c("pve", "pve_single")){
      ci <- ci_mat(purrr::map(pve, nm))
      ret[[paste0(nm, "_lower")]] <- ci$lower
      ret[[paste0(nm, "_upper")]] <- ci$upper
    }
    th <- simplify2array(purrr::map(pve, "pve_theta"))
    ret$pve_theta_lower <- apply(matrix(th, nrow = p), 1, quantile, prob = plower)
    ret$pve_theta_upper <- apply(matrix(th, nrow = p), 1, quantile, prob = pupper)
  }
  return(ret)
}

