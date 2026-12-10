## LD score regression: snp_ldsc, ldsc_rg and R_ldsc.
## Data are simulated directly from the LDSC model for independent variants:
## Cov(z_j) = Ce + N * l_j / M * Sg, where l_j is the LD score of variant j.
## With 2e5 variants the sd of an intercept estimate is about 0.02, and the default step-1 threshold
## (chi2 < 30) biases it slightly upward, so intercepts are checked to within 0.06.

sim_ldsc <- function(J = 2e5, Sg, Ce, N = 5e4, M = 1e6, seed = 1){
  set.seed(seed)
  p <- nrow(Sg)
  ld <- runif(J, 1, 200)
  E1 <- matrix(rnorm(J*p), J, p) %*% chol(Ce)
  E2 <- matrix(rnorm(J*p), J, p) %*% chol(Sg)
  Z <- E1 + sqrt(N*ld/M)*E2
  list(Z = Z, ld = ld, N = N, M = M, Sg = Sg, Ce = Ce)
}
ldsc_data <- function() cached("ldsc_data", {
  Sg <- matrix(c(0.3, 0.12, 0, 0.12, 0.2, -0.05, 0, -0.05, 0.25), 3, 3)
  Ce <- matrix(c(1, 0.3, 0.1, 0.3, 1.05, 0, 0.1, 0, 1), 3, 3)
  sim_ldsc(Sg = Sg, Ce = Ce)
})

test_that("snp_ldsc recovers heritability and intercept", {
  d <- ldsc_data()
  for(j in 1:3){
    r <- snp_ldsc(d$ld, d$M, d$Z[, j]^2, d$N, blocks = NULL)
    expect_close(unname(r[["h2"]]), d$Sg[j, j], 0.03)
    expect_close(unname(r[["int"]]), d$Ce[j, j], 0.06)
  }
  ## fixed intercept
  r <- snp_ldsc(d$ld, d$M, d$Z[, 1]^2, d$N, blocks = NULL, intercept = 1)
  expect_equal(unname(r[["int"]]), 1)
})

test_that("snp_ldsc gives jackknife standard errors with blocks", {
  d <- ldsc_data()
  r <- snp_ldsc(d$ld, d$M, d$Z[, 1]^2, d$N, blocks = 20)
  expect_named(r, c("int", "int_se", "h2", "h2_se"))
  expect_true(all(r[c("int_se", "h2_se")] > 0))
  expect_close(unname(r[["h2"]]), d$Sg[1, 1], 0.03)
})

test_that("ldsc_rg recovers genetic covariance, correlation and the cross-trait intercept", {
  d <- ldsc_data()
  r <- ldsc_rg(d$ld, d$M, d$Z[, 1], d$Z[, 2], d$N, d$N)
  expect_close(unname(r[["gencov"]]), d$Sg[1, 2], 0.02)
  expect_close(unname(r[["gencorr"]]), cov2cor(d$Sg)[1, 2], 0.05)
  expect_close(unname(r[["int"]]), d$Ce[1, 2], 0.06)
  expect_close(unname(r[["h2_1"]]), d$Sg[1, 1], 0.03)
  expect_close(unname(r[["h2_2"]]), d$Sg[2, 2], 0.03)
})

test_that("ldsc_rg jackknife results are symmetric in the two traits", {
  d <- ldsc_data()
  r12 <- ldsc_rg(d$ld, d$M, d$Z[, 1], d$Z[, 2], d$N, d$N, blocks = 20)
  r21 <- ldsc_rg(d$ld, d$M, d$Z[, 2], d$Z[, 1], d$N, d$N, blocks = 20)
  expect_equal(r12[["h2_1"]], r21[["h2_2"]])
  expect_equal(r12[["h2_1_se"]], r21[["h2_2_se"]])
  expect_equal(r12[["h2_2_se"]], r21[["h2_1_se"]])
  expect_equal(r12[["gencov_se"]], r21[["gencov_se"]])
  expect_true(all(r12[c("int_se", "gencov_se", "h2_1_se", "h2_2_se", "gencorr_se")] > 0))
})

test_that("R_ldsc recovers the residual and genetic covariance matrices", {
  d <- ldsc_data()
  Z <- d$Z; colnames(Z) <- c("a", "b", "c")
  r <- R_ldsc(Z, ldscores = d$ld, ld_size = d$M, N = rep(d$N, 3), return_gencov = TRUE,
              make_well_conditioned = FALSE)
  expect_close(unname(r$Se), d$Ce, 0.06)
  expect_close(unname(r$Sg), d$Sg, 0.03)
  expect_close(unname(r$Rg[1, 2]), cov2cor(d$Sg)[1, 2], 0.05)
  for(m in list(r$Se, r$Sg, r$Rg)){
    expect_true(isSymmetric(m))
    expect_equal(dimnames(m), list(colnames(Z), colnames(Z)))
  }
  ## without return_gencov only Se is returned
  r0 <- R_ldsc(Z, ldscores = d$ld, ld_size = d$M, N = rep(d$N, 3), make_well_conditioned = FALSE)
  expect_named(r0, "Se")
  expect_equal(r0$Se, r$Se)
})

test_that("R_ldsc accepts N as a numeric or integer vector or a matrix, with or without trait names", {
  d <- ldsc_data()
  Z <- d$Z[1:20000, ]
  ld <- d$ld[1:20000]
  ref <- R_ldsc(Z, ldscores = ld, ld_size = d$M, N = rep(d$N, 3), make_well_conditioned = FALSE)$Se
  r_int <- R_ldsc(Z, ldscores = ld, ld_size = d$M, N = as.integer(rep(d$N, 3)), make_well_conditioned = FALSE)$Se
  expect_equal(unname(r_int), unname(ref))
  Nmat <- matrix(d$N, nrow(Z), 3)
  r_mat <- R_ldsc(Z, ldscores = ld, ld_size = d$M, N = Nmat, make_well_conditioned = FALSE)$Se
  expect_equal(unname(r_mat), unname(ref))
  Zn <- Z; colnames(Zn) <- c("a", "b", "c")
  colnames(Nmat) <- colnames(Zn)
  r_named <- R_ldsc(Zn, ldscores = ld, ld_size = d$M, N = Nmat, make_well_conditioned = FALSE)$Se
  expect_equal(unname(r_named), unname(ref))
  r_named_vec <- R_ldsc(Zn, ldscores = ld, ld_size = d$M, N = rep(d$N, 3), make_well_conditioned = FALSE)$Se
  expect_equal(unname(r_named_vec), unname(ref))
})

test_that("R_ldsc make_well_conditioned returns a positive definite matrix within cond_num", {
  d <- ldsc_data()
  r <- R_ldsc(d$Z, ldscores = d$ld, ld_size = d$M, N = rep(d$N, 3), make_well_conditioned = TRUE, cond_num = 10)
  ev <- eigen(r$Se, only.values = TRUE)$values
  expect_true(all(ev > 0))
  expect_lte(max(ev)/min(ev), 10 + 1e-6)
})

test_that("R_ldsc with comparisons returns one row per requested pair", {
  d <- ldsc_data()
  Z <- d$Z; colnames(Z) <- c("a", "b", "c")
  comp <- data.frame(t1 = c("a", "b"), t2 = c("b", "c"))
  r <- R_ldsc(Z, ldscores = d$ld, ld_size = d$M, N = rep(d$N, 3), make_well_conditioned = FALSE,
              comparisons = comp, return_gencov = TRUE)
  expect_equal(nrow(r), 2)
  expect_close(r$intercept[1], d$Ce[1, 2], 0.06)
  expect_error(R_ldsc(Z, ldscores = d$ld, ld_size = d$M, N = rep(d$N, 3), comparisons = comp),
               "make_well_conditioned")
})

test_that("R_ldsc with blocks returns jackknife variances", {
  d <- ldsc_data()
  Z <- d$Z[1:20000, ]; colnames(Z) <- c("a", "b", "c")
  r <- R_ldsc(Z, ldscores = d$ld[1:20000], ld_size = d$M, N = rep(d$N, 3), return_gencov = TRUE,
              make_well_conditioned = FALSE, blocks = 10)
  for(nm in c("Se", "Ve", "Sg", "Vg", "Rg", "VRg")){
    expect_equal(dim(r[[nm]]), c(3, 3), label = nm)
  }
  expect_true(all(r$Ve > 0))
})
