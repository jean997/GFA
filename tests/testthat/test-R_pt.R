## Residual correlation from variants with large p-values.

sim_null_z <- function(n = 50000, R0, s0, pi_sig = 0, seed = 1){
  set.seed(seed)
  p <- nrow(R0)
  Z <- MASS::mvrnorm(n, rep(0, p), R0*outer(s0, s0))
  Z + matrix(rnorm(n*p, 0, 4)*(runif(n*p) < pi_sig), n, p)
}
R0 <- matrix(c(1, .6, .3, -.4,
               .6, 1, .5, 0,
               .3, .5, 1, .2,
               -.4, 0, .2, 1), 4, 4)
s0 <- c(1, 1.1, 0.95, 1.2)

test_that("R_pt corrects for selecting variants with large p-values", {
  Z <- sim_null_z(R0 = R0, s0 = s0)
  S <- matrix(1, nrow(Z), ncol(Z))
  up <- upper.tri(R0)
  for(thr in c(0.05, 0.2)){
    new <- R_pt(Z, S, p_val_thresh = thr, make_well_conditioned = FALSE)
    old <- R_pt(Z, S, p_val_thresh = thr, make_well_conditioned = FALSE, correct_truncation = FALSE)
    expect_lt(max(abs(new - R0)[up]), 0.03)
    ## the uncorrected estimate is attenuated toward zero
    expect_true(all(abs(old[up][R0[up] != 0]) < abs(R0[up][R0[up] != 0])))
    expect_equal(unname(diag(new)), rep(1, 4))
  }
})

test_that("R_pt with return_cor = FALSE estimates the error variances", {
  Z <- sim_null_z(R0 = R0, s0 = s0)
  S <- matrix(1, nrow(Z), ncol(Z))
  cv <- R_pt(Z, S, p_val_thresh = 0.05, return_cor = FALSE, make_well_conditioned = FALSE)
  expect_close(unname(sqrt(diag(cv))), s0, 0.02)
  expect_close(unname(cov2cor(cv)), R0, 0.03)
  cv_old <- R_pt(Z, S, p_val_thresh = 0.05, return_cor = FALSE, make_well_conditioned = FALSE,
                 correct_truncation = FALSE)
  expect_equal(unname(diag(cv_old)), rep(1, 4))
})

test_that("R_pt uses z = B_hat/S_hat, keeps trait names and returns a well conditioned matrix", {
  Z <- sim_null_z(n = 20000, R0 = R0, s0 = rep(1, 4), pi_sig = 0.02)
  S <- matrix(runif(length(Z), 0.5, 2), nrow(Z), ncol(Z))
  B <- Z*S
  colnames(B) <- colnames(S) <- c("a", "b", "c", "d")
  r <- R_pt(B, S, p_val_thresh = 0.05)
  expect_equal(dimnames(r), list(colnames(B), colnames(B)))
  expect_lt(max(abs(r - R0)), 0.05)
  ev <- eigen(r, only.values = TRUE)$values
  expect_true(all(ev > 0))
  expect_true(isSymmetric(unname(r)))
})

test_that("R_pt checks its inputs", {
  Z <- sim_null_z(n = 1000, R0 = R0, s0 = rep(1, 4))
  S <- matrix(1, nrow(Z), ncol(Z))
  expect_error(R_pt(Z, S[-1, ]))
  expect_error(R_pt(Z, S, p_val_thresh = 1.5), "between 0 and 1")
  expect_error(R_pt(Z, S, p_val_thresh = 0), "between 0 and 1")
  expect_error(R_pt(Z[1:2, ], S[1:2, ], p_val_thresh = 0.05), "Fewer than 3")
})
