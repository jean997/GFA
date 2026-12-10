## Argument checking in gfa_fit. These tests do not fit models (they fail before fitting),
## except where noted.

small_data <- function(){
  cached("small_data", sim_gfa(n = 300, seed = 2))
}

test_that("exactly one of Z_hat and B_hat must be supplied", {
  d <- small_data()
  S <- matrix(1, nrow(d$Z), ncol(d$Z))
  expect_error(gfa_fit(R = d$R), "exactly one of Z_hat and B_hat")
  expect_error(gfa_fit(Z_hat = d$Z, B_hat = d$Z, S = S, R = d$R), "exactly one of Z_hat and B_hat")
})

test_that("B_hat, S and N must be supplied in valid combinations", {
  d <- small_data()
  S <- matrix(1, nrow(d$Z), ncol(d$Z))
  expect_error(gfa_fit(B_hat = d$Z, R = d$R), "S must also be supplied")
  expect_error(gfa_fit(Z_hat = d$Z, S = S, N = d$N, R = d$R), "do not supply S")
  expect_error(gfa_fit(B_hat = d$Z, S = S, N = d$N, R = d$R), "N is not needed")
})

test_that("Z_hat must be a matrix", {
  d <- small_data()
  expect_error(gfa_fit(Z_hat = as.data.frame(d$Z), N = d$N, R = d$R), "class matrix")
})

test_that("N, N_case and pop_prev must have one entry per trait", {
  d <- small_data()
  p <- ncol(d$Z)
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N[-1], R = d$R), "expected length")
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, N_case = rep(NA, p), R = d$R), "also supply pop_prev")
  N_case <- c(2e4, rep(NA, p - 1))
  pop_prev <- c(0.1, rep(NA, p - 1))
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N[-1], N_case = N_case, pop_prev = pop_prev, R = d$R),
               "expected length")
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, N_case = N_case[-1], pop_prev = pop_prev, R = d$R),
               "expected length")
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, N_case = N_case, pop_prev = pop_prev[-1], R = d$R),
               "expected length")
})

test_that("R must be a symmetric, positive definite, well conditioned matrix of the right size", {
  d <- small_data()
  p <- ncol(d$Z)
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = default_R(p + 1)), "not compatible")
  R_asym <- d$R; R_asym[1, 2] <- 0.1
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = R_asym), "symmetric")
  R_npd <- matrix(0.9, p, p); diag(R_npd) <- 1; R_npd[1, 2] <- R_npd[2, 1] <- -0.9
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = R_npd), "positive definite")
  R_ill <- matrix(0.9999, p, p); diag(R_ill) <- 1
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = R_ill), "illconditioned")
})

test_that("F_init must have one row per trait, and fix_F/freeze_F need F_init", {
  d <- small_data()
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, fix_F = TRUE), "F_init not supplied")
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, freeze_F = TRUE), "F_init not supplied")
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, F_init = d$F[-1, ]), "one per trait")
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, F_init = d$F[, 1]), "one per trait")
})

test_that("unknown parameters and invalid kmax are rejected", {
  d <- small_data()
  expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, params = list(not_a_param = 1)),
               "Unknown parameter")
  for(k in list(-1, 1.5, c(1, 2))){
    expect_error(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R, params = list(kmax = k)),
                 "non-negative integer")
  }
})

test_that("missing N gives a warning that factors are on the z-score scale", {
  d <- small_data()
  ## stop before fitting by also passing an invalid kmax
  expect_warning(expect_warning(
    expect_error(gfa_fit(Z_hat = d$Z, R = d$R, params = list(kmax = -1)), "non-negative integer"),
    "Sample size not provided"), "Assuming equal sample sizes")
})
