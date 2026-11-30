#'@title Posterior means and variances of the GFA signal for new (or existing) variants
#'@param Y Matrix of z-scores (variants by traits), on the same scale and with the same
#'traits in the same order as the data used to produce `fit`.
#'@param fit A GFA fit produced by gfa_fit.
#'@param tol Tolerance passed to flash_backfit when estimating loadings for Y.
#'@param include_F_var If TRUE, posterior uncertainty in the estimated factors (from
#'the original fit) is added to the variance of LF^T. Loadings for Y are always estimated
#'conditional on the posterior mean of F.
#'@details
#'GFA models z-scores for variant i as
#'Y_i = F L_i + theta_i + E_i, with theta_i ~ N(0, D_theta) (D_theta diagonal) and
#'E_i ~ N(0, Sigma_E). Sigma_E = F_err F_err^T + s_e^2 I, where F_err are the fixed "error"
#'factors and s_e^2 is the fixed residual variance used when fitting.
#'
#'The signal is B_i = F L_i + theta_i, where F L_i includes both multi-trait and single-trait
#'factors. Loadings for the signal factors are estimated by refitting flash with F and all priors
#'fixed. Then, using p(L, theta | Y) = q(L) p(theta | L, Y), where
#'theta_i | L_i, Y_i ~ N(G (Y_i - F L_i), D_theta - G D_theta), G = D_theta (D_theta + Sigma_E)^{-1},
#'the posterior of B_i has
#'E[B_i] = (I - G) E[F L_i] + G Y_i and
#'Var[B_i] = D_theta - G D_theta + (I - G) Cov(F L_i) (I - G)^T.
#'Cov(F L_i) is computed under the (mean field) flash posterior, so posterior variances may be
#'somewhat too small.
#'
#'Note that V_Y is not equal to V_H_multi + V_H_single + V_theta because
#'the posteriors of LF^T and theta are negatively correlated.
#'@return A list with elements: H_pm and H_single_pm (posterior means of the multi-trait and
#'single-trait components of LF^T), theta_pm (posterior mean of theta), Y_pm (posterior mean of the
#'signal B = LF^T + theta), V_H_multi, V_H_single, V_theta, V_Y (corresponding marginal posterior
#'variances), R (residual Y - E[LF^T] including error factors) and s_theta (prior sd of theta for each trait).
#'All values are on the z-score scale.
#'@export
gfa_estL_theta_posthoc <- function(Y, fit, tol = 1e-5, include_F_var = TRUE){
  flash_fit <- fit$fit$flash_fit
  n_new <- nrow(Y)
  ntrait <- nrow(fit$fit$F_pm)
  if(ncol(Y) != ntrait) stop("Y must have ", ntrait, " columns.")

  ## Variance components
  s2_error <- 1/flash_fit_get_fixed_tau(flash_fit) # fixed part of residual variance
  s2_total <- 1/flash_fit_get_tau(flash_fit) # fixed part + trait-specific theta variance
  if(!length(s2_error) == 1 | !length(s2_total) == ntrait){
    stop("This function requires a fit with scalar fixed S and var_type = 2.")
  }
  s2_theta <- pmax(s2_total - s2_error, 0)

  nfactor <- fit$fit$n_factors
  n_single <- fit$num_single
  error_ix <- fit$error_ix
  n_error <- length(error_ix)
  n_est <- nfactor - n_single - n_error
  est_ix <- seq_len(n_est)
  single_ix <- n_est + seq_len(n_single)
  sig_ix <- c(est_ix, single_ix)

  ## Refit loadings for Y with F and priors on L fixed.
  ## Error factors are included so that L is estimated under correlated noise.
  fit_new <- refit_loadings_fixed_F(Y, flash_fit, S = sqrt(s2_total), tol = tol)

  L_pm <- fit_new$L_pm
  V_L <- fit_new$L_psd^2
  F_pm <- fit_new$F_pm # equal to EF
  if(include_F_var){
    V_F <- fit$fit$F_psd^2
  }else{
    V_F <- matrix(0, nrow = ntrait, ncol = nfactor)
  }

  ## Posterior means and (diagonal of) posterior covariance of each signal component.
  ## Under q, Cov(F L_i) = F diag(V_L_i) F^T + diag(sum_k E[L_ik^2] V_F_jk)
  comp_mean <- function(ix){
    L_pm[, ix, drop = FALSE] %*% t(F_pm[, ix, drop = FALSE])
  }
  comp_var_diag <- function(ix){
    V_L[, ix, drop = FALSE] %*% t(F_pm[, ix, drop = FALSE]^2) +
      (L_pm[, ix, drop = FALSE]^2 + V_L[, ix, drop = FALSE]) %*% t(V_F[, ix, drop = FALSE])
  }
  H_multi <- comp_mean(est_ix)
  V_H_multi <- comp_var_diag(est_ix)
  H_single <- comp_mean(single_ix)
  V_H_single <- comp_var_diag(single_ix)
  H <- H_multi + H_single

  ## Noise covariance used in the fit
  F_err <- F_pm[, error_ix, drop = FALSE]
  Sigma_E <- F_err %*% t(F_err) + diag(s2_error, nrow = ntrait)

  ## theta | L, Y
  D_theta <- diag(s2_theta, nrow = ntrait)
  G <- D_theta %*% solve(D_theta + Sigma_E)
  M <- diag(ntrait) - G
  V_theta_cond <- diag(D_theta - G %*% D_theta)

  theta_pm <- (Y - H) %*% t(G)
  R <- Y - L_pm %*% t(F_pm) # residual after removing all factors, including error factors
  Y_pm <- H + theta_pm

  ## diag(A Cov(F L_i) A^T) for A = M (signal) and A = G (theta)
  ## using F = F_pm[, sig_ix]; V_F terms are diagonal in traits
  quad_diag <- function(A){
    AF <- A %*% F_pm[, sig_ix, drop = FALSE]
    vF <- (L_pm[, sig_ix, drop = FALSE]^2 + V_L[, sig_ix, drop = FALSE]) %*% t(V_F[, sig_ix, drop = FALSE])
    V_L[, sig_ix, drop = FALSE] %*% t(AF^2) + vF %*% t(A^2)
  }
  V_Y <- quad_diag(M) + matrix(V_theta_cond, nrow = n_new, ncol = ntrait, byrow = TRUE)
  V_theta <- quad_diag(G) + matrix(V_theta_cond, nrow = n_new, ncol = ntrait, byrow = TRUE)

  dn <- dimnames(Y)
  for(nm in c("H_multi", "H_single", "theta_pm", "Y_pm", "V_H_multi", "V_H_single", "V_theta", "V_Y", "R")){
    x <- get(nm)
    dimnames(x) <- dn
    assign(nm, x)
  }
  message("Posterior means are returned on the z-score scale. Rescale by multiplying by standard errors.")
  return(list(H_pm = H_multi,
              H_single_pm = H_single,
              theta_pm = theta_pm,
              Y_pm = Y_pm,
              V_H_multi = V_H_multi,
              V_H_single = V_H_single,
              V_theta = V_theta,
              V_Y = V_Y,
              R = R,
              s_theta = sqrt(s2_theta)))
}


#'@title Estimate loadings for a new set of variants with factors fixed
#'@param Y Matrix of z-scores (variants by traits), on the same scale and with the same
#'traits in the same order as the data used to produce `fit`.
#'@param fit A GFA fit produced by gfa_fit.
#'@param tol Tolerance passed to flash_backfit.
#'@details Loadings are estimated by refitting flash with all factors (including single-trait and
#'error factors) fixed at their posterior means from `fit` and with the priors on the loadings fixed
#'at the priors estimated in `fit`.
#'@return A GFA fit object (as returned by gfa_wrapup) for Y. In addition to the usual elements,
#'it contains L_hat_psd, the posterior standard deviations of the multi-trait loadings on the same
#'scale as L_hat.
#'@export
gfa_estL_posthoc <- function(Y, fit, tol = 1e-5){
  flash_fit <- fit$fit$flash_fit
  s <- 1/sqrt(flash_fit_get_tau(flash_fit))
  nfactor <- fit$fit$n_factors
  n_est <- nfactor - fit$num_single - length(fit$error_ix)

  fit_new <- refit_loadings_fixed_F(Y, flash_fit, S = s, tol = tol)
  if(n_est > 0){
    fit_new <- flash_factors_unfix(fit_new, kset = seq_len(n_est))
  }

  ret <- gfa_wrapup(fit_new, method = fit$method, scale = fit$scale, n_single = fit$num_single)

  ## posterior sds of loadings, rescaled the same way as L_hat in gfa_wrapup
  if(n_est > 0){
    F_scaled <- ret$fit$F_pm
    if(!is.null(fit$scale)) F_scaled <- F_scaled/fit$scale
    row_scale <- sqrt(colSums(F_scaled^2))
    ret$L_hat_psd <- t(t(ret$fit$L_psd)*row_scale)[, seq_len(n_est), drop = FALSE]
  }else{
    ret$L_hat_psd <- NULL
  }
  return(ret)
}

## Refit loadings for Y with all factors and all priors on the loadings fixed at
## their values in flash_fit. S is a vector of standard deviations, one per trait.
refit_loadings_fixed_F <- function(Y, flash_fit, S, tol = 1e-5){
  EF <- flash_fit_get_pm(flash_fit, 2)
  gL <- flash_fit_get_g(flash_fit, 1) # g for factors doesn't matter because they are fixed
  nfactor <- ncol(EF)
  if(ncol(Y) != nrow(EF)) stop("Y must have ", nrow(EF), " columns.")
  fit_new <- flash_init(data = Y, S = S, var_type = NULL, S_dim = 2)
  for(i in seq_len(nfactor)){
    if(inherits(gL[[i]], "normalmix") && all(gL[[i]]$mean == 0)){
      if(length(gL[[i]]$mean) == 1){
        g_ebnm <- flash_ebnm(prior_family = "normal", g_init = gL[[i]], fix_g = TRUE)
      }else{
        g_ebnm <- flash_ebnm(prior_family = "normal_scale_mixture", g_init = gL[[i]], fix_g = TRUE)
      }
    }else{
      stop("Refitting loadings is only implemented for zero-centered normal and normal mixture priors on L. ",
           "Prior for factor ", i, " has class ", paste(class(gL[[i]]), collapse = ", "), ".")
    }
    fit_new <- flash_factors_init(fit_new,
                                  init = list(matrix(0, nrow = nrow(Y), ncol = 1), EF[, i, drop = FALSE]),
                                  ebnm_fn = g_ebnm)
  }
  fit_new <- fit_new %>%
    flash_factors_fix(kset = seq_len(nfactor), which_dim = "factors") %>%
    flash_backfit(tol = tol)
  return(fit_new)
}
