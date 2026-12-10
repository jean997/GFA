## Post-fit helpers: duplicate check, single-trait check, adding single-trait factors, nullcheck and
## the scaling in gfa_wrapup. Most tests build small flash fits directly.

## Flash fit with residual variance estimated per trait, as in GFA (no fixed error factors)
flash_base <- function(Y){
  flash_init(data = Y, S = 1, var_type = 2)
}
pn <- function() flash_ebnm(prior_family = "point_normal")

test_that("gfa_duplicate_check removes a near-copy of an estimated factor", {
  d <- sim_gfa(n = 3000, F = default_F()[, 1, drop = FALSE], R = diag(6), pi_theta = 0, seed = 11)
  f <- d$F[, 1]
  set.seed(1)
  fl <- quiet(flash_base(d$Z) %>%
    flash_factors_init(init = list(matrix(d$Z %*% f/sum(f^2), ncol = 1), matrix(f, ncol = 1)),
                       ebnm_fn = list(pn(), pn())) %>%
    flash_factors_init(init = list(matrix(0.5*d$Z %*% f/sum(f^2), ncol = 1),
                                   matrix(f + c(0.1, -0.1, 0.05, 0, 0, 0), ncol = 1)),
                       ebnm_fn = list(pn(), pn())) %>%
    flash_backfit(maxiter = 5))
  expect_equal(fl$n_factors, 2)
  fl2 <- quiet(gfa_duplicate_check(fl, dim = 2, check_thresh = 0.5))
  expect_equal(fl2$n_factors, 1)
  expect_gt(abs_cos(fl2$F_pm, matrix(f))[1, 1], 0.99)
  expect_gte(fl2$elbo, fl$elbo)
})

test_that("gfa_duplicate_check never removes fixed factors and removes duplicates of F_compare", {
  d <- sim_gfa(n = 3000, F = default_F()[, 1, drop = FALSE], R = diag(6), pi_theta = 0, seed = 12)
  f <- d$F[, 1]
  set.seed(1)
  fl <- quiet(flash_base(d$Z) %>%
    flash_factors_init(init = list(matrix(d$Z %*% f/sum(f^2), ncol = 1), matrix(f, ncol = 1)),
                       ebnm_fn = list(pn(), pn())) %>%
    flash_factors_fix(kset = 1, which_dim = "factors") %>%
    flash_factors_init(init = list(matrix(0.5*d$Z %*% f/sum(f^2), ncol = 1),
                                   matrix(f + c(0.1, -0.1, 0.05, 0, 0, 0), ncol = 1)),
                       ebnm_fn = list(pn(), pn())) %>%
    flash_backfit(maxiter = 5))
  expect_equal(fl$n_factors, 2)
  fl2 <- quiet(gfa_duplicate_check(fl, dim = 2, check_thresh = 0.5, F_compare = matrix(f)))
  expect_equal(fl2$n_factors, 1)
  ## the remaining factor is the fixed one
  expect_equal(my_flash_get_fixed_idx(fl2)$factors, 1)
  expect_equal(abs_cos(fl2$F_pm, matrix(f))[1, 1], 1, tolerance = 1e-8)
})

test_that("gfa_duplicate_check leaves distinct factors alone and checks dim", {
  fit <- main_fit()
  fl <- fit$fit
  fl2 <- quiet(gfa_duplicate_check(fl, dim = 2, check_thresh = 0.5))
  expect_equal(fl2$n_factors, fl$n_factors)
  expect_error(gfa_duplicate_check(fl, dim = 3), "dim must be 1 or 2")
})

test_that("gfa_singletrait_check converts a factor loaded on one trait into a fixed single-trait factor", {
  set.seed(13)
  n <- 3000; p <- 6
  Z <- matrix(rnorm(n*p), n, p)
  Z[, 2] <- Z[, 2] + rnorm(n, 0, 3)*(runif(n) < 0.1)
  set.seed(1)
  fl <- quiet(flash_base(Z) %>% flash_greedy(Kmax = 1, ebnm_fn = list(pn(), pn())))
  expect_equal(fl$n_factors, 1)
  expect_gt(max(abs(fl$F_pm[, 1]))/sqrt(sum(fl$F_pm[, 1]^2)), 0.9)
  st <- quiet(gfa_singletrait_check(fl, check_thresh = 0.9, params = gfa_default_parameters()))
  expect_equal(st$n_single, 1)
  expect_equal(st$n_est, 0)
  expect_equal(st$fit$n_factors, 1)
  expect_equal(my_flash_get_fixed_idx(st$fit)$factors, 1)
  ## the single-trait factor is exactly zero except for trait 2
  expect_equal(which(st$fit$F_pm[, 1] != 0), 2)
})

test_that("gfa_fit adds single-trait factors only for traits with trait-specific effects", {
  ## trait-specific effects only for traits 1 and 5
  set.seed(14)
  d <- sim_gfa(n = 4000, pi_theta = 0, seed = 14)
  n <- nrow(d$Z)
  for(j in c(1, 5)){
    d$Z[, j] <- d$Z[, j] + rnorm(n, 0, 3)*(runif(n) < 0.05)
  }
  set.seed(1)
  fit <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R))
  expect_equal(fit$num_single, 2)
  single_traits <- apply(abs(fit$F_hat_single), 2, which.max)
  expect_setequal(single_traits, c(1, 5))
})

test_that("add_single_trait_factor_prewrapup returns the fit unchanged if all single-trait factors exist", {
  fit <- main_fit()
  expect_equal(fit$num_single, 6)
  res <- quiet(add_single_trait_factor_prewrapup(fit$fit, params = gfa_default_parameters(),
                                                 num_single_fixed = fit$num_single,
                                                 num_error_fixed = length(fit$error_ix), ix = 1:6))
  expect_identical(res$fit, fit$fit)
  expect_equal(res$n_single, fit$num_single)
  expect_equal(res$n_error, length(fit$error_ix))
  expect_error(add_single_trait_factor_prewrapup(fit$fit, params = gfa_default_parameters(),
                                                 num_single_fixed = fit$num_single,
                                                 num_error_fixed = length(fit$error_ix), ix = 7),
               "ix should be between")
})

test_that("gfa_nullcheck removes zero factors and updates the counts for each role", {
  ## one real factor (estimated), a single-trait factor for a trait with no trait-specific effects,
  ## and a fixed error-like factor that does not fit the data
  d <- sim_gfa(n = 3000, F = default_F()[, 1, drop = FALSE], R = diag(6), pi_theta = 0, seed = 15)
  f <- d$F[, 1]
  e6 <- c(0, 0, 0, 0, 0, 1)
  set.seed(1)
  fl <- quiet(flash_base(d$Z) %>%
    flash_factors_init(init = list(matrix(d$Z %*% f/sum(f^2), ncol = 1), matrix(f, ncol = 1)),
                       ebnm_fn = list(pn(), pn())) %>%
    flash_factors_init(init = list(matrix(0, nrow(d$Z), 1), matrix(e6, ncol = 1)),
                       ebnm_fn = list(pn(), pn())) %>%
    flash_factors_fix(kset = 2, which_dim = "factors") %>%
    flash_backfit())
  nc <- quiet(gfa_nullcheck(fl, num_single_fixed = 1, num_error_fixed = 0))
  expect_equal(nc$n_est, 1)
  expect_equal(nc$n_single, 0)
  expect_equal(nc$n_error, 0)
  expect_equal(nc$fit$n_factors, 1)

  ## the same fixed factor, declared as an error factor, is kept: error factors represent R
  ## (this factor was zeroed by the backfit, so gfa_nullcheck warns)
  expect_warning(nc_err <- quiet(gfa_nullcheck(fl, num_single_fixed = 0, num_error_fixed = 1)),
                 "error factors")
  expect_equal(nc_err$n_est, 1)
  expect_equal(nc_err$n_error, 1)
  expect_equal(nc_err$fit$n_factors, 2)
  expect_equal(nc_err$fit$F_pm[, 2], fl$F_pm[, 2])

  ## nothing to remove in a finished GFA fit
  fit <- main_fit()
  nc2 <- quiet(gfa_nullcheck(fit$fit, num_single_fixed = fit$num_single, num_error_fixed = length(fit$error_ix)))
  expect_equal(nc2$n_est, ncol(fit$F_hat))
  expect_equal(nc2$n_single, fit$num_single)
  expect_equal(nc2$n_error, length(fit$error_ix))
})

test_that("gfa_wrapup puts F on the trait scale with unit-norm columns and rescales L inversely", {
  d <- main_data()
  fit <- main_fit()
  K <- ncol(fit$F_hat)
  fl <- fit$fit
  ## L F^T on the trait scale is unchanged by the normalization
  LF_z <- fl$L_pm[, 1:K, drop = FALSE] %*% t(fl$F_pm[, 1:K, drop = FALSE])
  LF_trait <- t(t(LF_z)/fit$scale)
  expect_equal(unname(fit$L_hat %*% t(fit$F_hat)), unname(LF_trait), tolerance = 1e-8)
  expect_equal(unname(colSums(fit$F_hat^2)), rep(1, K), tolerance = 1e-10)
  expect_equal(unname(colSums(fit$F_hat_single^2)), rep(1, fit$num_single), tolerance = 1e-10)
})
