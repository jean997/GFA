## GLS estimates of loadings with F fixed.

test_that("loadings_gls recovers loadings exactly without noise and matches the GLS formula", {
  set.seed(21)
  p <- 6; K <- 2; n <- 50
  F_mat <- default_F()
  L <- matrix(rnorm(n*K), n, K)
  R <- default_R(p)
  X <- L %*% t(F_mat)
  res <- loadings_gls(X = X, S = matrix(1, n, p), R = R, F_hat = F_mat)
  expect_equal(res$L, L, tolerance = 1e-10)

  ## with noise, compare with the explicit formula (F^T R^-1 F)^-1 F^T R^-1 x
  Xn <- X + MASS::mvrnorm(n, rep(0, p), R)
  res <- loadings_gls(X = Xn, S = matrix(1, n, p), R = R, F_hat = F_mat)
  Rinv <- solve(R)
  V <- solve(t(F_mat) %*% Rinv %*% F_mat)
  expect_equal(res$L, t(V %*% t(F_mat) %*% Rinv %*% t(Xn)), tolerance = 1e-10)
  expect_equal(res$S, matrix(sqrt(diag(V)), n, K, byrow = TRUE), tolerance = 1e-10)
})

test_that("loadings_gls with variant-specific standard errors matches the per-variant formula", {
  set.seed(22)
  p <- 6; K <- 2; n <- 20
  F_mat <- default_F()
  R <- default_R(p)
  X <- matrix(rnorm(n*p), n, p)
  S <- matrix(runif(n*p, 0.5, 2), n, p)
  res <- loadings_gls(X = X, S = S, R = R, F_hat = F_mat)
  Rinv <- solve(R)
  for(i in c(1, 7, 20)){
    W <- diag(1/S[i, ]) %*% Rinv %*% diag(1/S[i, ])
    V <- solve(t(F_mat) %*% W %*% F_mat)
    expect_equal(unname(res$L[i, ]), drop(V %*% t(F_mat) %*% W %*% X[i, ]), tolerance = 1e-10)
    expect_equal(unname(res$S[i, ]), sqrt(diag(V)), tolerance = 1e-10)
  }
})

test_that("gfa_loadings_gls gives loadings and p-values for each factor", {
  ## Use a fit with single-trait factors for only two traits. With single-trait factors for every
  ## trait there are more factors than traits and use_single = TRUE cannot be used.
  d <- sim_gfa(n = 4000, pi_theta = 0, seed = 23)
  n <- nrow(d$Z)
  set.seed(23)
  for(j in c(1, 5)){
    d$Z[, j] <- d$Z[, j] + rnorm(n, 0, 3)*(runif(n) < 0.05)
  }
  set.seed(1)
  fit <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R))
  expect_lte(ncol(fit$F_hat) + fit$num_single, ncol(d$Z))
  B <- t(t(d$Z)/sqrt(d$N))
  S <- matrix(1/sqrt(d$N), nrow(d$Z), ncol(d$Z), byrow = TRUE)
  res <- gfa_loadings_gls(B, S, fit)
  K <- ncol(fit$F_hat) + fit$num_single
  expect_equal(dim(res$L), c(nrow(d$Z), K))
  expect_equal(dim(res$P), c(nrow(d$Z), K))
  expect_true(all(res$P >= 0 & res$P <= 1))
  ## GLS loadings are unshrunk, so they are noisier than the (sparse) posterior means, but they agree
  ## in sign where the posterior mean is large
  for(k in seq_len(ncol(fit$F_hat))){
    big <- abs(fit$L_hat[, k]) > quantile(abs(fit$L_hat[, k]), 0.98)
    expect_gt(mean(sign(res$L[big, k]) == sign(fit$L_hat[big, k])), 0.95)
    expect_gt(cor(res$L[, k], fit$L_hat[, k]), 0.5)
  }
  res2 <- gfa_loadings_gls(B, S, fit, use_single = FALSE)
  expect_equal(ncol(res2$L), ncol(fit$F_hat))
})

test_that("gfa_loadings_gls errors clearly when there are more factors than traits", {
  fit <- main_fit()
  d <- main_data()
  expect_gt(ncol(fit$F_hat) + fit$num_single, ncol(d$Z))
  B <- t(t(d$Z)/sqrt(d$N))
  S <- matrix(1/sqrt(d$N), nrow(d$Z), ncol(d$Z), byrow = TRUE)
  expect_error(gfa_loadings_gls(B, S, fit), "no more factors than traits.*use_single = FALSE")
  expect_error(loadings_gls(X = d$Z, S = 0*d$Z + 1, F_hat = cbind(diag(6), 1)), "no more factors than traits")
})

test_that("gfa_loadings_gls uses R + D_theta as the error covariance", {
  d <- sim_gfa(n = 4000, pi_theta = 0, seed = 23)
  n <- nrow(d$Z)
  set.seed(23)
  for(j in c(1, 5)){
    d$Z[, j] <- d$Z[, j] + rnorm(n, 0, 3)*(runif(n) < 0.05)
  }
  set.seed(1)
  fit <- quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R))
  ff <- fit$fit$flash_fit
  ## flash residual variance is lambda_min + D_theta
  lmin <- min(eigen(fit$R)$values)
  expect_equal(1/ff$given.tau, lmin, tolerance = 1e-8)
  D_theta <- 1/ff$tau - 1/ff$given.tau
  expect_true(all(D_theta >= 0))
  expect_equal(unname(fit$fit$residuals_sd^2), unname(lmin + D_theta), tolerance = 1e-8)
  B <- t(t(d$Z)/sqrt(d$N))
  S <- matrix(1/sqrt(d$N), n, ncol(d$Z), byrow = TRUE)
  res <- gfa_loadings_gls(B, S, fit)
  ref <- loadings_gls(X = d$Z, S = 0*d$Z + 1, R = fit$R + diag(D_theta),
                      F_hat = cbind(fit$F_hat, fit$F_hat_single)*fit$scale)
  expect_equal(res$L, ref$L, tolerance = 1e-10)
  expect_equal(res$S, ref$S, tolerance = 1e-10)
})
