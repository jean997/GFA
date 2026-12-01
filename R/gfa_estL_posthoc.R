#'@title Posterior means and variances of the GFA signal for new (or existing) variants
#'@param Y Matrix of z-scores (variants by traits), on the same scale and with the same
#'traits in the same order as the data used to produce `fit`.
#'@param fit A GFA fit produced by gfa_fit.
#'@param tol Tolerance passed to flash_backfit when estimating loadings for Y.
#'@param include_F_var If TRUE, posterior uncertainty in the estimated factors (from
#'the original fit) is added to the variance of LF^T. Loadings for Y are always estimated
#'conditional on the posterior mean of F.
#'@param whiten If TRUE, the error factors and theta are integrated out before estimating the
#'loadings of the signal factors (see Details). If FALSE (the default), the loadings of the
#'signal and error factors are estimated together under the mean field flash posterior.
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
#'With `whiten = FALSE`, q(L) is obtained by refitting flash with all factors, including the error
#'factors, so the loadings on the signal and error factors are treated as independent. When a signal
#'factor is close to collinear with an error factor this can substantially underestimate the
#'posterior variance of the signal loadings (and distort their posterior means).
#'With `whiten = TRUE`, the error factor loadings, theta and E are integrated out exactly, giving
#'Y_i | L_i ~ N(F_sig L_i, Omega) with Omega = Sigma_E + D_theta. The data and signal factors are
#'whitened by Omega and q(L) is obtained by refitting flash with only the signal factors and
#'independent unit-variance noise. The posterior is then mean field only across signal factors.
#'In both cases the priors on the loadings are fixed at their values in `fit`.
#'
#'Note that V_Y is not equal to V_H_multi + V_H_single + V_theta because
#'the posteriors of LF^T and theta are negatively correlated.
#'@return A list with elements: H_pm and H_single_pm (posterior means of the multi-trait and
#'single-trait components of LF^T), theta_pm (posterior mean of theta), Y_pm (posterior mean of the
#'signal B = LF^T + theta), V_H_multi, V_H_single, V_theta, V_Y (corresponding marginal posterior
#'variances), R (residual Y - E[LF^T] including error factors), s_theta (prior sd of theta for each trait)
#'and whiten. All values are on the z-score scale.
#'@export
gfa_estL_theta_posthoc <- function(Y, fit, tol = 1e-5, include_F_var = TRUE, whiten = FALSE){
  flash_fit <- fit$fit$flash_fit
  n_new <- nrow(Y)
  ntrait <- nrow(fit$fit$F_pm)
  if(ncol(Y) != ntrait) stop("Y must have ", ntrait, " columns.")

  ## Variance components and factor roles
  nm <- posthoc_noise_model(fit)
  s2_theta <- nm$s2_theta
  nfactor <- nm$nfactor
  est_ix <- nm$est_ix
  single_ix <- nm$single_ix
  sig_ix <- nm$sig_ix
  error_ix <- nm$error_ix

  F_pm <- flash_fit_get_pm(flash_fit, 2) # F is fixed at its posterior mean
  if(!whiten){
    ## Refit loadings for Y with F and priors on L fixed.
    ## Error factors are included so that L is estimated under correlated noise.
    fit_new <- refit_loadings_fixed_F(Y, flash_fit, S = sqrt(nm$s2_total), tol = tol)
    L_pm <- fit_new$L_pm
    V_L <- fit_new$L_psd^2
  }else{
    ## Refit only the signal loadings, with error factors and theta integrated out.
    w <- refit_loadings_whitened(Y, flash_fit, sig_ix = sig_ix, Omega = nm$Omega, tol = tol)
    L_pm <- V_L <- matrix(0, nrow = n_new, ncol = nfactor)
    L_pm[, sig_ix] <- w$L_pm
    V_L[, sig_ix] <- w$L_psd^2
    ## E[a | Y] for error loadings a: a | L, Y has mean F_err^T Omega^{-1} (Y - F_sig L),
    ## which is linear in L. Only used for the residual R.
    if(length(error_ix) > 0){
      Rsig <- Y - L_pm[, sig_ix, drop = FALSE] %*% t(F_pm[, sig_ix, drop = FALSE])
      L_pm[, error_ix] <- Rsig %*% solve(nm$Omega, F_pm[, error_ix, drop = FALSE])
      V_L[, error_ix] <- NA # not used
    }
  }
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

  ## theta | L, Y
  D_theta <- diag(s2_theta, nrow = ntrait)
  G <- D_theta %*% solve(nm$Omega)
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
  for(nm_x in c("H_multi", "H_single", "theta_pm", "Y_pm", "V_H_multi", "V_H_single", "V_theta", "V_Y", "R")){
    x <- get(nm_x)
    dimnames(x) <- dn
    assign(nm_x, x)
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
              s_theta = sqrt(s2_theta),
              whiten = whiten))
}


#'@title Estimate loadings for a new set of variants with factors fixed
#'@param Y Matrix of z-scores (variants by traits), on the same scale and with the same
#'traits in the same order as the data used to produce `fit`.
#'@param fit A GFA fit produced by gfa_fit.
#'@param tol Tolerance passed to flash_backfit.
#'@param whiten If TRUE, the error factors and the trait-specific (theta) variance are integrated out
#'before estimating the loadings of the multi-trait and single-trait factors. See
#'\code{\link{gfa_estL_theta_posthoc}} for details.
#'@details Loadings are estimated by refitting flash with all factors (including single-trait and
#'error factors) fixed at their posterior means from `fit` and with the priors on the loadings fixed
#'at the priors estimated in `fit`.
#'
#'With `whiten = TRUE`, the returned `fit` element is the flash fit to the whitened data, which
#'contains only the multi-trait and single-trait factors (in whitened coordinates), so `error_ix` is
#'empty. `L_hat`, `L_hat_psd`, `F_hat`, `F_hat_single` and `gfa_pve` are on the same scales as
#'with `whiten = FALSE`. As with `whiten = FALSE`, `gfa_pve$genet_var` does not include
#'the trait-specific (theta) variance, so `gfa_pve$pve_theta` is zero.
#'@return A GFA fit object (as returned by gfa_wrapup) for Y. In addition to the usual elements,
#'it contains L_hat_psd, the posterior standard deviations of the multi-trait loadings on the same
#'scale as L_hat, and whiten.
#'@export
gfa_estL_posthoc <- function(Y, fit, tol = 1e-5, whiten = FALSE){
  flash_fit <- fit$fit$flash_fit
  nfactor <- fit$fit$n_factors
  n_est <- nfactor - fit$num_single - length(fit$error_ix)

  if(!whiten){
    s <- 1/sqrt(flash_fit_get_tau(flash_fit))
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
    ret$whiten <- FALSE
    return(ret)
  }

  ntrait <- nrow(fit$fit$F_pm)
  if(ncol(Y) != ntrait) stop("Y must have ", ntrait, " columns.")
  nm <- posthoc_noise_model(fit)
  sig_ix <- nm$sig_ix
  w <- refit_loadings_whitened(Y, flash_fit, sig_ix = sig_ix, Omega = nm$Omega, tol = tol)

  ## Rescale as in gfa_wrapup: F is scaled to the trait scale and columns are normalized,
  ## with loadings scaled inversely.
  EF <- flash_fit_get_pm(flash_fit, 2)[, sig_ix, drop = FALSE]
  scale <- fit$scale
  F_scaled <- EF
  if(!is.null(scale)) F_scaled <- F_scaled/scale
  row_scale <- sqrt(colSums(F_scaled^2))
  F_norm <- t(t(F_scaled)/row_scale)
  L_scaled <- t(t(w$L_pm)*row_scale)
  L_psd_scaled <- t(t(w$L_psd)*row_scale)

  est_ix <- seq_len(n_est)
  single_ix <- n_est + seq_len(nm$n_single)
  ret <- list(fit = w$fit,
              method = fit$method,
              L_hat = if(n_est > 0) L_scaled[, est_ix, drop = FALSE] else NULL,
              F_hat = if(n_est > 0) F_norm[, est_ix, drop = FALSE] else NULL,
              F_hat_single = if(nm$n_single > 0) F_norm[, single_ix, drop = FALSE] else NULL,
              num_single = nm$n_single,
              error_ix = c(),
              scale = scale)
  if(length(sig_ix) > 0){
    ## Same calculation as pve2: E[sum_i (L_ik F_jk)^2] on the standardized trait scale,
    ## with F fixed so E[F_jk^2] = F_jk^2. Theta variance is fixed in the refit, so it does not
    ## contribute (as with whiten = FALSE).
    EL2 <- w$L_pm^2 + w$L_psd^2
    sc2 <- if(is.null(scale)) 1 else scale^2
    sj <- t(t(EF^2)*colSums(EL2))/sc2
    ret$gfa_pve <- split_pve(sj, n_est = n_est, n_single = nm$n_single, gvar_theta = rep(0, ntrait))
  }
  if(n_est > 0){
    ret$L_hat_psd <- L_psd_scaled[, est_ix, drop = FALSE]
  }else{
    ret$L_hat_psd <- NULL
  }
  ret$whiten <- TRUE
  return(ret)
}

## Noise model and factor roles of a GFA fit, used by the posthoc functions.
## Factors are ordered estimated, single-trait, error.
## Omega = F_err F_err^T + s2_error I + D_theta is the marginal covariance of Y_i given the
## signal loadings.
posthoc_noise_model <- function(fit){
  flash_fit <- fit$fit$flash_fit
  ntrait <- nrow(fit$fit$F_pm)
  s2_error <- 1/flash_fit_get_fixed_tau(flash_fit) # fixed part of residual variance
  s2_total <- 1/flash_fit_get_tau(flash_fit) # fixed part + trait-specific theta variance
  if(!length(s2_error) == 1 | !length(s2_total) == ntrait){
    stop("This function requires a fit with scalar fixed S and var_type = 2.")
  }
  s2_theta <- pmax(s2_total - s2_error, 0)

  nfactor <- fit$fit$n_factors
  n_single <- fit$num_single
  error_ix <- fit$error_ix
  n_est <- nfactor - n_single - length(error_ix)
  est_ix <- seq_len(n_est)
  single_ix <- n_est + seq_len(n_single)

  EF <- flash_fit_get_pm(flash_fit, 2)
  F_err <- EF[, error_ix, drop = FALSE]
  Sigma_E <- F_err %*% t(F_err) + diag(s2_error, nrow = ntrait)
  Omega <- Sigma_E + diag(s2_theta, nrow = ntrait)
  return(list(s2_error = s2_error, s2_total = s2_total, s2_theta = s2_theta,
              nfactor = nfactor, n_single = n_single,
              est_ix = est_ix, single_ix = single_ix, sig_ix = c(est_ix, single_ix),
              error_ix = error_ix, Sigma_E = Sigma_E, Omega = Omega))
}

## ebnm function for the loadings of factor i, with the prior fixed at g
fixed_L_ebnm <- function(g, i){
  if(inherits(g, "normalmix") && all(g$mean == 0)){
    if(length(g$mean) == 1){
      return(flash_ebnm(prior_family = "normal", g_init = g, fix_g = TRUE))
    }else{
      return(flash_ebnm(prior_family = "normal_scale_mixture", g_init = g, fix_g = TRUE))
    }
  }
  stop("Refitting loadings is only implemented for zero-centered normal and normal mixture priors on L. ",
       "Prior for factor ", i, " has class ", paste(class(g), collapse = ", "), ".")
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
    fit_new <- flash_factors_init(fit_new,
                                  init = list(matrix(0, nrow = nrow(Y), ncol = 1), EF[, i, drop = FALSE]),
                                  ebnm_fn = fixed_L_ebnm(gL[[i]], i))
  }
  fit_new <- fit_new %>%
    flash_factors_fix(kset = seq_len(nfactor), which_dim = "factors") %>%
    flash_backfit(tol = tol)
  return(fit_new)
}

## Refit loadings of the signal factors sig_ix with F and the priors on L fixed at their values
## in flash_fit, after integrating out everything else. Y_i | L_i ~ N(F_sig L_i, Omega), so with
## Omega = U^T U, Y_i^T U^{-1} has mean L_i^T F_sig^T U^{-1} and identity covariance.
## Returns posterior means and sds of the signal loadings (n x length(sig_ix)) and the flash fit.
refit_loadings_whitened <- function(Y, flash_fit, sig_ix, Omega, tol = 1e-5){
  EF <- flash_fit_get_pm(flash_fit, 2)
  gL <- flash_fit_get_g(flash_fit, 1)
  n <- nrow(Y)
  if(ncol(Y) != nrow(EF)) stop("Y must have ", nrow(EF), " columns.")
  if(length(sig_ix) == 0){
    return(list(L_pm = matrix(0, nrow = n, ncol = 0), L_psd = matrix(0, nrow = n, ncol = 0), fit = NULL))
  }
  U_inv <- backsolve(chol(Omega), diag(ncol(Y)))
  Y_w <- Y %*% U_inv
  F_w <- t(U_inv) %*% EF[, sig_ix, drop = FALSE]
  fit_w <- flash_init(data = Y_w, S = 1, var_type = NULL)
  for(j in seq_along(sig_ix)){
    fit_w <- flash_factors_init(fit_w,
                                init = list(matrix(0, nrow = n, ncol = 1), F_w[, j, drop = FALSE]),
                                ebnm_fn = fixed_L_ebnm(gL[[sig_ix[j]]], sig_ix[j]))
  }
  fit_w <- fit_w %>%
    flash_factors_fix(kset = seq_along(sig_ix), which_dim = "factors") %>%
    flash_backfit(tol = tol)
  return(list(L_pm = fit_w$L_pm, L_psd = fit_w$L_psd, fit = fit_w))
}
