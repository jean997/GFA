## gfa_rebackfit: continuing a fit keeps factor roles and does not lower the objective.

test_that("gfa_rebackfit of a finished fit keeps factor roles and the objective", {
  fit <- main_fit()
  set.seed(1)
  fit2 <- quiet(gfa_rebackfit(fit))
  expect_equal(ncol(fit2$F_hat), ncol(fit$F_hat))
  expect_equal(fit2$num_single, fit$num_single)
  expect_equal(length(fit2$error_ix), length(fit$error_ix))
  expect_gte(fit2$fit$elbo, fit$fit$elbo - 1e-6)
  expect_true(all(diag(abs_cos(fit2$F_hat, fit$F_hat)) > 0.999))
  expect_equal(fit2$R, fit$R)
})

test_that("gfa_rebackfit finishes a fit that stopped at max_iter", {
  d <- main_data()
  set.seed(10)
  fit_short <- suppressWarnings(quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, params = list(max_iter = 2))))
  ## not wrapped up: no F_hat yet
  expect_null(fit_short$F_hat)
  expect_false(is.null(fit_short$fit$flash_fit$maxiter.reached))

  fit_done <- quiet(gfa_rebackfit(fit_short, params = gfa_default_parameters()))
  expect_null(fit_done$fit$flash_fit$maxiter.reached)
  expect_equal(ncol(fit_done$F_hat), ncol(d$F))
  expect_true(all(apply(abs_cos(d$F/sqrt(d$N), fit_done$F_hat), 1, max) > 0.95))
  expect_equal(fit_done$fit$n_factors, ncol(fit_done$F_hat) + fit_done$num_single + length(fit_done$error_ix))
})

test_that("gfa_rebackfit keeps factors fixed at F_init", {
  d <- main_data()
  F1 <- (d$F/sqrt(d$N))[, 1, drop = FALSE]
  set.seed(1)
  fit_frz <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, F_init = F1, freeze_F = TRUE))
  fit2 <- quiet(gfa_rebackfit(fit_frz))
  expect_equal(fit2$num_est_fixed, 1)
  expect_equal(abs_cos(fit2$F_hat[, 1, drop = FALSE], F1)[1, 1], 1, tolerance = 1e-8)
  expect_equal(fit2$num_single, fit_frz$num_single)
  expect_equal(length(fit2$error_ix), length(fit_frz$error_ix))
})
