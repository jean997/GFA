## Posthoc estimation of loadings and of the signal B = LF^T + theta for new or existing variants:
## gfa_estL_posthoc and gfa_estL_theta_posthoc, with and without whitening.

## Fit with no signal factors at all (only error factors): kmax = 0 and no single-trait factors
nosignal_fit <- function() cached("nosignal_fit", {
  d <- main_data()
  set.seed(1)
  quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, params = list(kmax = 0), single_check = FALSE))
})

## Fit with one multi-trait factor and no single-trait factors. The data have no trait-specific
## effects: with single_check = FALSE, sparse trait-specific effects would be fit as extra factors.
onefactor_data <- function() cached("onefactor_data", sim_gfa(n = 3000, F = default_F()[, 1, drop = FALSE],
                                                              pi_theta = 0, seed = 7))
onefactor_fit <- function() cached("onefactor_fit", {
  d <- onefactor_data()
  set.seed(1)
  quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, single_check = FALSE))
})

test_that("gfa_estL_posthoc on the training data reproduces the fitted loadings", {
  d <- main_data()
  fit <- main_fit()
  ph <- quiet(gfa_estL_posthoc(d$Z, fit, tol = 1e-8))
  expect_false(ph$whiten)
  expect_equal(dim(ph$L_hat), dim(fit$L_hat))
  expect_equal(abs(ph$F_hat), abs(fit$F_hat), tolerance = 1e-8)
  ## not exact: the refit fixes F at its posterior mean, while the original fit integrates over F
  for(k in seq_len(ncol(fit$L_hat))){
    expect_gt(cor(ph$L_hat[, k], fit$L_hat[, k]), 0.99)
  }
  expect_equal(dim(ph$L_hat_psd), dim(fit$L_hat))
  expect_true(all(ph$L_hat_psd >= 0))

  ## the whitened version uses a different (non mean field) posterior, so loadings are close but not equal
  phw <- quiet(gfa_estL_posthoc(d$Z, fit, tol = 1e-8, whiten = TRUE))
  expect_true(phw$whiten)
  expect_equal(abs(phw$F_hat), abs(fit$F_hat), tolerance = 1e-8)
  for(k in seq_len(ncol(fit$L_hat))){
    expect_gt(cor(phw$L_hat[, k], fit$L_hat[, k]), 0.95)
  }
})

test_that("whitened gfa_estL_posthoc output has the same structure as the non-whitened output", {
  d <- main_data()
  fit <- main_fit()
  ph <- quiet(gfa_estL_posthoc(d$Z, fit))
  phw <- quiet(gfa_estL_posthoc(d$Z, fit, whiten = TRUE))
  expect_length(phw$error_ix, 0)
  expect_equal(phw$num_single, ph$num_single)
  expect_equal(dim(phw$L_hat), dim(ph$L_hat))
  expect_equal(dim(phw$L_hat_psd), dim(ph$L_hat_psd))
  expect_equal(dim(phw$F_hat_single), dim(ph$F_hat_single))
  ## pve is split into multi-trait and single-trait parts, as in gfa_fit. Theta variance is fixed in
  ## the refit and not included in genet_var, in both versions.
  for(nm in c("pve", "pve_single", "pve_theta", "genet_var")){
    expect_equal(NROW(phw$gfa_pve[[nm]]), NROW(ph$gfa_pve[[nm]]), label = nm)
    expect_equal(NCOL(phw$gfa_pve[[nm]]), NCOL(ph$gfa_pve[[nm]]), label = nm)
  }
  expect_equal(dim(phw$gfa_pve$pve), c(ncol(d$Z), ncol(fit$F_hat)))
  expect_equal(dim(phw$gfa_pve$pve_single), c(ncol(d$Z), fit$num_single))
  expect_equal(unname(phw$gfa_pve$pve_theta), rep(0, ncol(d$Z)))
  expect_equal(unname(ph$gfa_pve$pve_theta), rep(0, ncol(d$Z)))
  expect_equal(unname(rowSums(phw$gfa_pve$pve) + rowSums(phw$gfa_pve$pve_single)), rep(1, ncol(d$Z)))
  expect_true(all(phw$gfa_pve$pve >= 0 & phw$gfa_pve$pve <= 1 + 1e-8))
  expect_equal(phw$scale, fit$scale)
})

test_that("gfa_estL_theta_posthoc returns nonnegative variances with the right dimensions and names", {
  d <- main_data()
  fit <- main_fit()
  Y <- d$Z[1:500, ]
  rownames(Y) <- paste0("snp", 1:500)
  for(w in c(FALSE, TRUE)){
    ph <- quiet(gfa_estL_theta_posthoc(Y, fit, whiten = w))
    expect_equal(ph$whiten, w)
    for(nm in c("H_pm", "H_single_pm", "theta_pm", "Y_pm", "V_H_multi", "V_H_single", "V_theta", "V_Y", "R")){
      expect_equal(dim(ph[[nm]]), dim(Y), label = paste(nm, "whiten =", w))
      expect_equal(dimnames(ph[[nm]]), dimnames(Y), label = paste(nm, "whiten =", w))
    }
    for(nm in c("V_H_multi", "V_H_single", "V_theta", "V_Y")){
      expect_true(all(ph[[nm]] >= -1e-12), label = paste(nm, "whiten =", w))
    }
    expect_equal(ph$Y_pm, ph$H_pm + ph$H_single_pm + ph$theta_pm)
    expect_length(ph$s_theta, ncol(Y))
  }
})

test_that("gfa_estL_theta_posthoc rejects data with the wrong number of traits", {
  d <- main_data()
  fit <- main_fit()
  for(w in c(FALSE, TRUE)){
    expect_error(gfa_estL_theta_posthoc(d$Z[1:10, -1], fit, whiten = w), "columns")
  }
  expect_error(gfa_estL_posthoc(d$Z[1:10, -1], fit, whiten = TRUE), "columns")
})

test_that("with no signal factors the posterior is the closed-form linear shrinkage", {
  d <- main_data()
  fit <- nosignal_fit()
  expect_null(fit$F_hat)
  expect_equal(fit$num_single, 0)
  Y <- d$Z[1:500, ]
  nm <- posthoc_noise_model(fit)
  D <- diag(nm$s2_theta)
  G <- D %*% solve(nm$Omega)
  V_closed <- matrix(diag(D - G %*% D), nrow(Y), ncol(Y), byrow = TRUE)
  for(w in c(FALSE, TRUE)){
    ph <- quiet(gfa_estL_theta_posthoc(Y, fit, whiten = w))
    expect_equal(unname(ph$Y_pm), unname(Y %*% t(G)), tolerance = 1e-8, label = paste("Y_pm, whiten =", w))
    expect_equal(unname(ph$V_Y), V_closed, tolerance = 1e-8, label = paste("V_Y, whiten =", w))
    expect_true(all(ph$H_pm == 0))
  }
})

test_that("whitened and mean-field posteriors agree when there are no error factors", {
  d <- sim_gfa(n = 2000, R = diag(6), seed = 8)
  set.seed(1)
  fit <- quiet(gfa_fit(Z_hat = d$Z, N = d$N))
  expect_length(fit$error_ix, 0)
  ph <- quiet(gfa_estL_theta_posthoc(d$Z, fit, tol = 1e-10))
  phw <- quiet(gfa_estL_theta_posthoc(d$Z, fit, tol = 1e-10, whiten = TRUE))
  expect_equal(phw$Y_pm, ph$Y_pm, tolerance = 1e-4)
  expect_equal(phw$V_Y, ph$V_Y, tolerance = 1e-4)
})

test_that("the whitened posterior satisfies Tweedie's formula", {
  ## For B_i = F L_i + theta_i observed with noise covariance Sigma_E, the Jacobian of the exact
  ## posterior mean is J = Cov(B_i | Y_i) Sigma_E^{-1}, so diag(J Sigma_E) = diag Cov(B_i | Y_i).
  ## With one signal factor the whitened posterior is exact (given F and the priors), so this
  ## should hold up to finite-difference and optimization error. SURE relies on this identity.
  skip_on_cran()
  d <- onefactor_data()
  fit <- onefactor_fit()
  expect_equal(ncol(fit$F_hat), 1)
  expect_equal(fit$num_single, 0)
  Y <- d$Z[1:200, ]
  post <- function(Y){
    quiet(gfa_estL_theta_posthoc(Y, fit, tol = 1e-12, include_F_var = FALSE, whiten = TRUE))
  }
  p0 <- post(Y)
  Sigma_E <- posthoc_noise_model(fit)$Sigma_E
  delta <- 1e-4
  JS <- 0*Y
  for(k in seq_len(ncol(Y))){
    Yp <- Y; Yp[, k] <- Yp[, k] + delta
    Ym <- Y; Ym[, k] <- Ym[, k] - delta
    dh <- (post(Yp)$Y_pm - post(Ym)$Y_pm)/(2*delta) # dh_ij/dY_ik
    JS <- JS + t(t(dh)*Sigma_E[, k])
  }
  expect_equal(unname(JS), unname(p0$V_Y), tolerance = 1e-3)
})
