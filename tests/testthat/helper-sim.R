## Shared simulation helpers and cached fits for the GFA tests.

## Run expr without printing flashier progress or messages. Warnings are passed through.
quiet <- function(expr){
  out <- NULL
  invisible(utils::capture.output(out <- suppressMessages(expr)))
  out
}

## Simulate z-scores from the GFA model on the z-score scale:
## Z = L F^T + theta + E, E_i ~ N(0, R), with sparse L and theta.
## F (p x K) is on the z-score scale. N is returned so that F/sqrt(N) is the trait scale.
sim_gfa <- function(n = 4000, F = default_F(), R = default_R(nrow(F)),
                    pi_L = 0.1, sd_L = 3, pi_theta = 0.05, sd_theta = 2,
                    N = rep(1e5, nrow(F)), seed = 1){
  set.seed(seed)
  p <- nrow(F); K <- ncol(F)
  L <- matrix(rnorm(n*K, 0, sd_L)*(runif(n*K) < pi_L), n, K)
  theta <- matrix(rnorm(n*p, 0, sd_theta)*(runif(n*p) < pi_theta), n, p)
  E <- MASS::mvrnorm(n, rep(0, p), R)
  B <- L %*% t(F) + theta
  Z <- B + E
  colnames(Z) <- paste0("trait", seq_len(p))
  list(Z = Z, B = B, L = L, F = F, theta = theta, R = R, N = N)
}

## Two block-structured factors over 6 traits
default_F <- function(){
  cbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0.5, 1, 1, 1))
}
default_R <- function(p){
  diag(p)*0.6 + 0.4
}

## Absolute cosine similarity between columns of A and B (columns of A by columns of B)
abs_cos <- function(A, B){
  A <- t(t(A)/sqrt(colSums(A^2)))
  B <- t(t(B)/sqrt(colSums(B^2)))
  abs(crossprod(A, B))
}

## Fits that several test files use are computed once per test run.
.gfa_test_cache <- new.env()
cached <- function(name, expr){
  if(!exists(name, envir = .gfa_test_cache, inherits = FALSE)){
    assign(name, expr, envir = .gfa_test_cache)
  }
  get(name, envir = .gfa_test_cache)
}

## Main simulated data set and GFA fit (two factors, correlated noise, sample sizes given)
main_data <- function() cached("main_data", sim_gfa())
main_fit <- function() cached("main_fit", {
  d <- main_data()
  set.seed(10)
  quiet(gfa_fit(Z_hat = d$Z, N = d$N, R = d$R))
})

## Absolute tolerance check: all elements of x within tol of y
expect_close <- function(x, y, tol, label = NULL){
  x <- unname(as.numeric(x)); y <- unname(as.numeric(y))
  expect_equal(length(x), length(y))
  expect_lt(max(abs(x - y)), tol, label = label)
}
