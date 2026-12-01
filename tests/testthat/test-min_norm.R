## Matching estimated factors to true factors.

F_true <- cbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0.5, 1, 1, 1), c(1, -1, 0, 1, -1, 0))

test_that("min_norm finds an exact match up to permutation, sign and scale", {
  F_hat <- F_true[, c(3, 1, 2)] %*% diag(c(-2, 3, 0.5))
  r <- quiet(min_norm(f_true = F_true, f_hat = F_hat, return_Q = TRUE))
  expect_equal(r$frob_n, 0, tolerance = 1e-10)
  sol <- r$solution[order(r$solution$true_ix), ]
  expect_equal(sol$est_ix, c(2, 3, 1))
  expect_equal(sol$match_score, rep(1, 3), tolerance = 1e-10)
  expect_equal(unname(r$best_est), unname(norm_cols(F_true)$A), tolerance = 1e-10)
})

test_that("min_norm penalizes missing and extra factors", {
  ## one true factor not estimated
  r <- quiet(min_norm(f_true = F_true, f_hat = F_true[, 1:2]))
  expect_equal(r$frob_n, 1, tolerance = 1e-10)
  expect_true(any(is.na(r$solution$est_ix) & r$solution$true_ix == 3))
  ## one extra estimated factor
  r <- quiet(min_norm(f_true = F_true[, 1:2], f_hat = F_true))
  expect_equal(r$frob_n, 1, tolerance = 1e-10)
  extra <- r$solution[is.na(r$solution$true_ix), ]
  expect_equal(extra$est_ix, 3)
  expect_true(is.na(extra$match_score))
})

test_that("min_norm removes single-trait factors before matching", {
  F_hat <- cbind(F_true[, 1:2], c(0, 0, 0, 0, 0, 1))
  r <- quiet(min_norm(f_true = F_true[, 1:2], f_hat = F_hat))
  expect_equal(r$frob_n, 0, tolerance = 1e-10)
  expect_equal(find_single_trait(F_hat), 3)
  expect_length(find_single_trait(F_true), 0)
})
