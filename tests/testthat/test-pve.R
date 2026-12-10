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

test_that("gfa_credints gives F and L intervals for the multi-trait factors that widen with the level", {
  d <- main_data()
  fit <- main_fit()
  p <- ncol(d$Z); K <- ncol(fit$F_hat)
  set.seed(2)
  ci95 <- suppressWarnings(quiet(gfa_credints(fit, nsamp = 100, level = 0.05, type = c("F", "L"),
                                              variant_ix = 1:50)))
  set.seed(2)
  ci50 <- suppressWarnings(quiet(gfa_credints(fit, nsamp = 100, level = 0.5, type = c("F", "L"),
                                              variant_ix = 1:50)))
  expect_equal(dim(ci95$F_lower), c(p, K))
  expect_equal(dim(ci95$L_lower), c(50, K))
  expect_true(all(ci95$F_lower <= ci95$F_upper))
  expect_true(all(ci95$L_lower <= ci95$L_upper))
  ## same samples, so the 50% intervals are inside the 95% intervals
  expect_true(all(ci50$F_lower >= ci95$F_lower - 1e-12 & ci50$F_upper <= ci95$F_upper + 1e-12))
  expect_true(all(ci50$L_lower >= ci95$L_lower - 1e-12 & ci50$L_upper <= ci95$L_upper + 1e-12))
  ## F intervals are on the same scale as F_hat and contain most of it
  expect_gt(mean(fit$F_hat >= ci95$F_lower - 1e-6 & fit$F_hat <= ci95$F_upper + 1e-6), 0.9)
})

test_that("pve_from_sample on a posterior sample has the same structure as gfa_pve", {
  fit <- main_fit()
  set.seed(3)
  s <- fit$fit$sampler(n = 1)[[1]]
  F_orig <- fit$fit$F_pm
  row_scale <- sqrt(colSums((F_orig/fit$scale)^2))
  s$L <- t(t(s$L)*row_scale)
  s$F <- t(t(s$F/fit$scale)/row_scale)
  pv <- pve_from_sample(fit, s)
  for(nm in c("genet_var", "pve", "pve_single", "pve_theta")){
    expect_equal(NROW(pv[[nm]]), NROW(fit$gfa_pve[[nm]]), label = nm)
    expect_equal(NCOL(pv[[nm]]), NCOL(fit$gfa_pve[[nm]]), label = nm)
  }
  expect_equal(unname(rowSums(pv$pve) + rowSums(pv$pve_single) + pv$pve_theta), rep(1, nrow(F_orig)))
  ## close to the posterior mean pve
  expect_lt(max(abs(pv$pve - fit$gfa_pve$pve)), 0.15)
})

test_that("gfa_one_sample_from_prior simulates data with the dimensions of the fit", {
  skip_if_not_installed("GWASBrewer")
  d <- main_data()
  fit <- main_fit()
  set.seed(4)
  s <- gfa_one_sample_from_prior(fit)
  expect_equal(dim(s$Y), dim(d$Z))
  expect_equal(dim(s$Ymean), dim(d$Z))
  expect_true(all(is.finite(s$Y)))
  ## noise is drawn independently for each trait
  E <- s$Y - s$Ymean
  expect_false(isTRUE(all.equal(E[, 1], E[, 2])))
})
