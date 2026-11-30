#'@export
add_single_trait_factor_prewrapup <- function(fit, params, num_single_fixed, num_error_fixed,  ix){
  flash_fit <- fit[["flash_fit"]]

  N <- fit$n_factors
  p <- nrow(fit$F_pm)
  if(!all(ix %in% 1:p)){
    stop("ix should be between 1 and ", ncol(flash_fit[["Y"]]), "\n")
  }

  n_est <- fit$n_factors - num_single_fixed - num_error_fixed
  est_ix <- seq_len(n_est)
  if(num_single_fixed > 0){
    single_ix <- n_est + (1:num_single_fixed)
    cat(single_ix, "\n")
    single_traits <- which(rowSums(fit$F_pm[,single_ix, drop = FALSE]) != 0)
    stopifnot(length(single_traits) == num_single_fixed)
    if(all(ix %in% single_traits)){
      message("All requested single-trait factors are already present")
      return(list(fit = fit, n_est = n_est, n_single = num_single_fixed, n_error = num_error_fixed))
    }
    ix <- ix[!ix %in% single_traits]
  }else{
    single_ix <- c()
  }

  if(num_error_fixed > 0){
    error_ix <- n_est + num_single_fixed + (1:num_error_fixed)
  }else{
    error_ix <- c()
  }


  lft <- flashier:::lowrank.expand(flash_fit[["EF"]])
  resid <- flash_fit[["Y"]] - lft
  stF <- matrix(0, nrow = ncol(resid), ncol = length(ix))
  for(i in seq_along(ix)){
    stF[ix[i], i] <- 1
  }


  fitn <- flash_fit %>%
    flash_factors_init(init = list(resid[,ix, drop = FALSE], stF),
                       ebnm_fn = list(params$ebnm_fn_L, params$ebnm_fn_F)) %>%
    flash_factors_fix(., kset = (N + 1):(N + length(ix)), which_dim = "factors") %>%
    flash_backfit()

  new_single_ix <- (N + 1):(N + length(ix))
  new_order <- c(est_ix, single_ix, new_single_ix, error_ix )
  num_single_fixed <- num_single_fixed + length(ix)

  fitn <- flash_factors_reorder(fitn, new_order)

  fitn <- gfa_nullcheck(fitn, num_single_fixed = num_single_fixed, num_error_fixed = num_error_fixed)

  return(fitn)

}
