## Error factors encode the supplied R and must survive the null checks in wrap-up.
## Example adapted from yuriisa's regression test in PR #15: R is misspecified (off-diagonal 0.2,
## independent noise), so an unrestricted null check removes its only error factor.

error_factor_data <- function(){
  set.seed(401)
  F <- matrix(c(1, 0.7, -0.6, 0.2), 4, 1)
  Y <- matrix(rnorm(800), 800, 1) %*% t(3*F) + matrix(rnorm(3200), 800, 4)
  R <- matrix(0.2, 4, 4)
  diag(R) <- 1
  list(Y = Y, R = R, N = rep(100, 4))
}

## the error factors of a fit reproduce R (here R - 0.8 I has rank one, so the
## representation is exact)
expect_reproduces_R <- function(fit, R){
  expect_gt(length(fit$error_ix), 0)
  W <- fit$fit$F_pm[, fit$error_ix, drop = FALSE]
  expect_equal(tcrossprod(W) + diag(1 - R[1, 2], nrow(R)), R, tolerance = 1e-10)
}

test_that("gfa_fit keeps the error factors for a misspecified R", {
  d <- error_factor_data()
  params <- gfa_default_parameters()
  params$kmax <- 2
  set.seed(10)
  fit <- quiet(gfa_fit(d$Y, N = d$N, R = d$R, params = params))
  expect_reproduces_R(fit, d$R)
  expect_equal(fit$fit$n_factors, ncol(fit$F_hat) + fit$num_single + length(fit$error_ix))
  expect_equal(fit$R, d$R)
})

test_that("gfa_rebackfit keeps the error factors for a misspecified R", {
  d <- error_factor_data()
  params <- gfa_default_parameters()
  params$kmax <- 2
  set.seed(10)
  raw <- quiet(gfa_fit(d$Y, N = d$N, R = d$R, params = params, wrapup = FALSE))
  fit <- quiet(gfa_rebackfit(raw, params = params))
  expect_reproduces_R(fit, d$R)
  fit2 <- quiet(gfa_rebackfit(fit))
  expect_reproduces_R(fit2, d$R)
})
