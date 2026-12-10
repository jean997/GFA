## Remove estimated and single-trait factors that do not improve the objective.
## Assumes factors are ordered: estimated, single-trait (fixed), error (fixed).
## Error factors encode the supplied error correlation R and are never nullchecked or removed;
## removing them would silently change the error model while the returned R stays the same.
## (Thanks to yuriisa, PR #15, for identifying this.)
gfa_nullcheck <- function(fit, num_single_fixed, num_error_fixed, tol = NULL){
  stopifnot(inherits(fit, "flash"))
  n_est <- fit$n_factors - num_single_fixed - num_error_fixed
  stopifnot(n_est >= 0)
  est_ix <- seq_len(n_est)
  single_ix <- n_est + seq_len(num_single_fixed)
  error_ix <- n_est + num_single_fixed + seq_len(num_error_fixed)
  check_ix <- c(est_ix, single_ix)

  ## Use remove = FALSE: with remove = TRUE, flash_nullcheck also removes zero factors
  ## outside kset.
  if(length(check_ix) > 0){
    fit <- flash_nullcheck(fit, kset = check_ix, remove = FALSE, tol = tol)
  }
  zero_ix <- intersect(check_ix, which(fit$flash_fit$is.zero))
  if(any(fit$flash_fit$is.zero[error_ix])){
    warning("Some error factors (which represent R) are numerically zero. ",
            "The fit may not fully reflect the supplied R.")
  }
  n_est <- n_est - sum(est_ix %in% zero_ix)
  n_single <- num_single_fixed - sum(single_ix %in% zero_ix)
  if(length(zero_ix) > 0){
    fit <- flash_factors_remove(fit, kset = zero_ix)
  }

  return(list(fit = fit, n_est = n_est, n_single = n_single, n_error = num_error_fixed))
}
