## assumes order of estimated, single fixed, error fixed
gfa_nullcheck <- function(fit, num_single_fixed, num_error_fixed){
  stopifnot(inherits(fit, "flash"))
  n_est <- fit$n_factors - num_single_fixed - num_error_fixed
  est_ix <- seq_len(n_est)
  single_ix <- n_est + seq_len(num_single_fixed)
  error_ix <- n_est + num_single_fixed + seq_len(num_error_fixed)
  fit <- flash_nullcheck(fit, remove = FALSE)
  zero_ix <- which(fit$flash_fit$is.zero)
  if(length(zero_ix) > 0){
    n_est <- n_est - sum(est_ix %in% zero_ix)
    n_single <- num_single_fixed - sum(single_ix %in% zero_ix)
    n_error <- num_error_fixed - sum(error_ix %in% zero_ix)
    fit <- flash_factors_remove(fit, kset = zero_ix)
  }else{
    n_single <- num_single_fixed
    n_error <- num_error_fixed
  }

  return(list(fit = fit, n_est = n_est, n_single = n_single, n_error = n_error))
}
