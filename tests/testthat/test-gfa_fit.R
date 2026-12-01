## Fitting behavior of gfa_fit: recovery of planted factors, output structure, fixed and frozen F,
## kmax = 0, scale handling and the fit without R.

test_that("gfa_fit recovers planted factors", {
  d <- main_data()
  fit <- main_fit()
  expect_equal(ncol(fit$F_hat), ncol(d$F))
  ## each true factor (trait scale) has a close match among the estimated factors
  cs <- abs_cos(d$F/sqrt(d$N), fit$F_hat)
  expect_true(all(apply(cs, 1, max) > 0.95))
  ## and the match is one to one
  expect_equal(sort(apply(cs, 1, which.max)), seq_len(ncol(d$F)))
})

test_that("gfa_fit output has consistent structure", {
  d <- main_data()
  fit <- main_fit()
  n <- nrow(d$Z); p <- ncol(d$Z)
  K <- ncol(fit$F_hat)
  expect_equal(dim(fit$F_hat), c(p, K))
  expect_equal(dim(fit$L_hat), c(n, K))
  expect_equal(unname(colSums(fit$F_hat^2)), rep(1, K), tolerance = 1e-8)
  ## factors are ordered estimated, single-trait, error
  n_total <- fit$fit$n_factors
  expect_equal(n_total, K + fit$num_single + length(fit$error_ix))
  expect_equal(fit$error_ix, seq(K + fit$num_single + 1, n_total))
  if(fit$num_single > 0){
    expect_equal(dim(fit$F_hat_single), c(p, fit$num_single))
    ## each single-trait factor is nonzero for exactly one trait
    expect_true(all(colSums(abs(fit$F_hat_single) > 1e-8) == 1))
  }
  ## proportion of heritability explained, split into multi-trait, single-trait and theta parts
  pv <- fit$gfa_pve
  expect_equal(dim(pv$pve), c(p, K))
  expect_equal(dim(pv$pve_single), c(p, fit$num_single))
  expect_length(pv$pve_theta, p)
  expect_length(pv$genet_var, p)
  expect_equal(unname(rowSums(pv$pve) + rowSums(pv$pve_single) + pv$pve_theta), rep(1, p))
  for(x in list(pv$pve, pv$pve_single, pv$pve_theta)){
    expect_true(all(x >= -1e-12 & x <= 1 + 1e-8))
  }
  ## a single-trait factor only explains heritability of its own trait
  if(fit$num_single > 0){
    expect_true(all((abs(fit$F_hat_single) > 1e-8) | (pv$pve_single < 1e-8)))
  }
  expect_equal(fit$scale, sqrt(d$N))
  expect_equal(fit$method, "fixed_factors")
})

test_that("gfa_fit finds no shared factors when there is no shared signal", {
  ## With sparse trait-specific effects and correlated noise, GFA sometimes keeps a factor that is
  ## nearly single-trait (e.g. seed 3: normalized loading 0.92 on one trait, pve 0.76 for that trait
  ## and at most 0.03 for the others). So the test checks that no factor explains a meaningful share
  ## of heritability for more than one trait.
  for(s in 2:4){
    d <- sim_gfa(n = 4000, F = matrix(0, 6, 1), seed = s)
    set.seed(1)
    fit <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R))
    if(is.null(fit$F_hat)) next
    K <- ncol(fit$F_hat)
    expect_true(all(colSums(fit$gfa_pve$pve > 0.05) <= 1), label = paste("seed", s))
  }
})

test_that("fix_F keeps F_init and can add factors; freeze_F adds no multi-trait factors", {
  d <- main_data()
  F1 <- (d$F/sqrt(d$N))[, 1, drop = FALSE]
  set.seed(1)
  fit_fix <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, F_init = F1, fix_F = TRUE))
  expect_equal(fit_fix$num_est_fixed, 1)
  expect_equal(abs_cos(fit_fix$F_hat[, 1, drop = FALSE], F1)[1, 1], 1, tolerance = 1e-8)
  ## the second true factor is found by the greedy search
  expect_gte(ncol(fit_fix$F_hat), 2)
  expect_gt(max(abs_cos(fit_fix$F_hat[, -1, drop = FALSE], (d$F/sqrt(d$N))[, 2, drop = FALSE])), 0.95)

  set.seed(1)
  fit_frz <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, F_init = F1, freeze_F = TRUE))
  expect_equal(ncol(fit_frz$F_hat), 1)
  expect_equal(fit_frz$num_est_fixed, 1)
  expect_equal(abs_cos(fit_frz$F_hat, F1)[1, 1], 1, tolerance = 1e-8)
})

test_that("fix_F with kmax = 0 gives the same fit as freeze_F", {
  d <- main_data()
  F1 <- (d$F/sqrt(d$N))[, 1, drop = FALSE]
  set.seed(5)
  fit_frz <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, F_init = F1, freeze_F = TRUE))
  set.seed(5)
  fit_k0 <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, F_init = F1, fix_F = TRUE,
                          params = list(kmax = 0)))
  expect_equal(fit_k0$F_hat, fit_frz$F_hat)
  expect_equal(fit_k0$L_hat, fit_frz$L_hat)
  expect_equal(fit_k0$num_single, fit_frz$num_single)
  expect_equal(fit_k0$error_ix, fit_frz$error_ix)
})

test_that("kmax = 0 gives no multi-trait factors; single-trait factors only with single_check", {
  d <- main_data()
  set.seed(1)
  fit0 <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, params = list(kmax = 0)))
  expect_null(fit0$F_hat)
  expect_gt(fit0$num_single, 0)
  ## pve is still reported for the single-trait factors
  expect_equal(dim(fit0$gfa_pve$pve), c(ncol(d$Z), 0))
  expect_equal(dim(fit0$gfa_pve$pve_single), c(ncol(d$Z), fit0$num_single))
  expect_equal(fit0$fit$n_factors, fit0$num_single + length(fit0$error_ix))

  set.seed(1)
  fit0n <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, params = list(kmax = 0), single_check = FALSE))
  expect_null(fit0n$F_hat)
  expect_equal(fit0n$num_single, 0)
  expect_null(fit0n$gfa_pve)
  expect_equal(fit0n$fit$n_factors, length(fit0n$error_ix))
})

test_that("Z_hat with N, B_hat with S and Z_hat alone give consistent factors", {
  ## unequal sample sizes so the scales differ between traits
  N <- c(1e5, 2e5, 5e4, 1e5, 3e5, 8e4)
  d <- sim_gfa(n = 3000, N = N, seed = 4)
  S <- matrix(1/sqrt(N), nrow(d$Z), length(N), byrow = TRUE)
  B_hat <- d$Z*S

  set.seed(2)
  fit_zn <- quiet(gfa_fit(Z_hat = d$Z, N = N, R = d$R))
  set.seed(2)
  fit_bs <- quiet(gfa_fit(B_hat = B_hat, S = S, R = d$R))
  set.seed(2)
  fit_z <- suppressWarnings(quiet(gfa_fit(Z_hat = d$Z, R = d$R)))

  ## B_hat/S gives the same z-scores and a scale proportional to sqrt(N)
  expect_equal(fit_bs$scale, sqrt(N/N[1]))
  expect_equal(abs(fit_bs$F_hat), abs(fit_zn$F_hat), tolerance = 1e-6)
  ## without N, F is on the z-score scale: proportional to F*sqrt(N) on the trait scale
  expect_equal(fit_z$scale, rep(1, length(N)))
  F_z <- fit_zn$F_hat*sqrt(N)
  cs <- abs_cos(F_z, fit_z$F_hat)
  expect_true(all(diag(cs) > 1 - 1e-6))
})

test_that("gfa_fit without R (or with R = I) uses the independent-noise method", {
  d <- sim_gfa(n = 3000, R = diag(6), seed = 6)
  set.seed(3)
  fit_null <- quiet(gfa_fit(Z_hat = d$Z, N = d$N))
  expect_equal(fit_null$method, "noR")
  expect_null(fit_null$error_ix)
  expect_equal(ncol(fit_null$F_hat), 2)
  expect_true(all(apply(abs_cos(d$F/sqrt(d$N), fit_null$F_hat), 1, max) > 0.95))

  set.seed(3)
  fit_I <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = diag(6)))
  expect_equal(fit_I$method, "noR")
  expect_equal(fit_I$F_hat, fit_null$F_hat)
})
