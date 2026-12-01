## Proportion of heritability explained and its credible intervals.

test_that("gfa_credints returns intervals for multi-trait, single-trait and theta pve", {
  d <- main_data()
  fit <- main_fit()
  p <- ncol(d$Z); K <- ncol(fit$F_hat)
  set.seed(1)
  ci <- suppressWarnings(quiet(gfa_credints(fit, nsamp = 50, type = "pve")))
  expect_equal(dim(ci$pve_lower), c(p, K))
  expect_equal(dim(ci$pve_upper), c(p, K))
  expect_equal(dim(ci$pve_single_lower), c(p, fit$num_single))
  expect_equal(dim(ci$pve_single_upper), c(p, fit$num_single))
  expect_length(ci$pve_theta_lower, p)
  expect_length(ci$pve_theta_upper, p)
  expect_true(all(ci$pve_lower <= ci$pve_upper))
  expect_true(all(ci$pve_single_lower <= ci$pve_single_upper))
  expect_true(all(ci$pve_theta_lower <= ci$pve_theta_upper))
  ## intervals cover the posterior mean estimate for the larger entries
  big <- fit$gfa_pve$pve > 0.1
  expect_true(mean(fit$gfa_pve$pve[big] >= ci$pve_lower[big] - 0.05 &
                   fit$gfa_pve$pve[big] <= ci$pve_upper[big] + 0.05) > 0.9)
})

test_that("pve credible intervals include factors fixed at F_init", {
  d <- main_data()
  F1 <- (d$F/sqrt(d$N))[, 1, drop = FALSE]
  set.seed(1)
  fit_fix <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, F_init = F1, fix_F = TRUE))
  set.seed(1)
  ci <- suppressWarnings(quiet(gfa_credints(fit_fix, nsamp = 20, type = c("pve", "F"))))
  expect_equal(ncol(ci$pve_lower), ncol(fit_fix$F_hat))
  expect_equal(ncol(ci$F_lower), ncol(fit_fix$F_hat))
})
