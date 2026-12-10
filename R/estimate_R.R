
#'@title Calculate matrix of error correlations using LD-score regression.
#'@param Z_hat matrix of z-scores
#'@param ldscores vector of ldscores
#'@param ld_size Number of variants used to compute ldscores
#'@param N vector of sample sizes, length equal to number of columns of Z_hat
#'@param return_gencov If TRUE, the function will return genetic covariance in addition to residual covariance/correlation.
#'@param make_well_conditioned If TRUE, residual covariance will be projected to the nearest positive definite
#'matrix with condition number at least cond_num
#'@param cond_num Condition number used if make_well_conditioned = TRUE
#'@param blocks If not NULL, use jackknife to estimate the standard error of estimates.
#'@param ncores Number of cores to use for jackknifing
#'@return A list with some or all of the following elements. Se: Estimate of residual covariance Ve: Variance of Se.
#' Sg: genetic covariance Vg: Variance fo Sg. Rg: Genetic correlation, VRg: Variance of Rg.
#'@export
R_ldsc <- function(Z_hat,
                   ldscores,
                   ld_size,
                   N,
                   return_gencov = FALSE,
                   make_well_conditioned = TRUE,
                   cond_num = 1e5-1,
                   blocks = NULL,
                   ncores = 1,
                   comparisons = NULL){
  M <- ncol(Z_hat)
  J <- nrow(Z_hat)
  stopifnot(is.numeric(ldscores) & is.null(dim(ldscores)))
  stopifnot(length(ldscores) == J)
  if(is.matrix(N)){
    stopifnot(nrow(N) == J & identical(colnames(N),colnames(Z_hat)))
  }else if(is.numeric(N)){
    stopifnot(length(N)== M)
    N <- matrix(rep(N, each = J), nrow = J)
    colnames(N) <- colnames(Z_hat)
  }else{
    stop("N must be a numeric vector with one value per trait or a numeric matrix the same size as Z_hat.")
  }
  storage.mode(N) <- "double" # avoid integer overflow in products of sample sizes

  if(!is.null(colnames(Z_hat))){
    trait_names <- colnames(Z_hat)
  }else{
    trait_names <- 1:ncol(Z_hat)
  }
  if(is.null(comparisons)){
    #res <- expand.grid(trait1 = 1:M, trait2 = 1:M) %>%
    #  filter(trait1 <= trait2)

    # data.table better for ram, but not necessary to do all that here
    # generate M (M+1) / 2 unique pairs instead of expand M^2 and filter to M (M+1)/2

    # trait1_idx: 1, 1, 2, 1, 2, 3, 1, 2, 3, 4
    # trait2_idx: 1, 2, 2, 3, 3, 3, 4, 4, 4, 4

    res <- data.frame(
      trait1_idx = sequence(seq_len(M)),
      trait2_idx = rep(seq_len(M), times = seq_len(M))
    )
    # use trait names instead of indices
    res$trait1 <- trait_names[res$trait1_idx]
    res$trait2 <- trait_names[res$trait2_idx]

    return_matrix <- TRUE

  }else{
    if(make_well_conditioned){
      stop("Cannot use make_well_conditioned and comparisons argument together.")
    }
    if(!ncol(comparisons) == 2){
      stop("Comparisons should have two columns")
    }
    if(! (all(comparisons[,1] %in% trait_names) & all(comparisons[,2] %in% trait_names))){
      stop(paste0("Comparisons contains values out of provided trait names in Z_hat"))
    }
    res <- comparisons
    names(res) <- c("trait1", "trait2")
    return_matrix <- FALSE
  }

  vals <- map2(res$trait1, res$trait2, function(i, j){
    ix <- which(!is.na(Z_hat[,i]) & !is.na(Z_hat[,j]))
    rg <- ldsc_rg(ld_score = ldscores[ix], ld_size = ld_size,
            z1 = Z_hat[ix,i], z2 = Z_hat[ix,j],
            #h2_1 = h2[[i]], h2_2 = h2[[j]],
            h2_1 = NULL, h2_2 = NULL,
            sample_size_1 = N[ix,i], sample_size_2 = N[ix,j],
            blocks = blocks,
            ncores = ncores)
    rg
  })

  res$intercept <- map(vals, 1) %>% unlist()


  if(return_matrix){
    Se <- make_symm_matrix(res, "trait1", "trait2", "intercept", traits_ordered=trait_names)

    if(make_well_conditioned){
      Se <- Matrix::nearPD(Se, corr = FALSE, keepDiag = TRUE,
                         posd.tol = 1/cond_num)$mat
      Se <- as.matrix(Se)
    }
    ret <- list("Se" = Se)
  }else{
    ret <- res
  }

  if(!return_gencov & is.null(blocks)){
    return(ret)
  }

  if(!is.null(blocks)){
    val_resid_ve <- map(vals, 2) %>% unlist()
    val_gencov <- map(vals, 3) %>% unlist()
    val_gencor <- map(vals, 11) %>% unlist()
    val_gencov_ve <- map(vals, 4) %>% unlist()
    val_gencor_ve <- map(vals, 12) %>% unlist()
  }else{
    val_gencov <- map(vals, 2) %>% unlist()
    val_gencor <- map(vals, 7) %>% unlist()
  }

  if(return_gencov){
    ## genetic covariance matrix
    res$gencov <- val_gencov
    res$gencor <- val_gencor
    if(return_matrix){
      ret$Sg <-make_symm_matrix(res, "trait1", "trait2", "gencov", traits_ordered=trait_names)
      ret$Rg <- make_symm_matrix(res, "trait1", "trait2", "gencor", traits_ordered=trait_names)
    }
  }

  if(!is.null(blocks)){
    res$intercept_var <- val_resid_ve^2
    if(return_matrix){
      ret$Ve <- make_symm_matrix(res, "trait1", "trait2", "intercept_var", traits_ordered=trait_names)
    }
    if(return_gencov){
      ## genetic covariance matrix
      res$gencov_var <- val_gencov_ve^2
      ## genetic correlation matrix
      res$gencor_var <- val_gencor_ve^2

      if(return_matrix){
        ret$Vg <- make_symm_matrix(res, "trait1", "trait2", "gencov_var", traits_ordered=trait_names)
        ret$VRg <- make_symm_matrix(res, "trait1", "trait2", "gencor_var", traits_ordered=trait_names)
      }
    }
  }
  if(!return_matrix){
    return(res)
  }
  return(ret)
}


# simpler version of make_symm_matrix that reduces copies of data & preserves trait names
# if you leave traits_ordered null, we will give order back alphabetically
make_symm_matrix <- function(x, row_name, col_name, value_name,
                             traits_ordered = NULL,
                             keep_trait_names = TRUE) {
  r <- as.character(x[[row_name]])
  c <- as.character(x[[col_name]])
  v <- x[[value_name]]

  if (is.null(traits_ordered)) {
    traits_ordered <- sort(unique(c(as.character(r), as.character(c))))
  }

  # strip NA entries from traits_ordered
  # x will have no NAs, but the colnames of Z_hat might because of the construction of Z_work in 3_R_ldsc_strip.R
  traits_ordered <- traits_ordered[!is.na(traits_ordered)]

  ri <- match(r, traits_ordered)
  ci <- match(c, traits_ordered)

  if (anyNA(ri) || anyNA(ci)) {
    stop("Some row/column labels in `x` were not found in `traits_ordered`.")
  }

  out <- matrix(
    NA_real_,
    nrow = length(traits_ordered),
    ncol = length(traits_ordered),
    dimnames = if (keep_trait_names) list(traits_ordered, traits_ordered) else NULL
  )

  out[cbind(ri, ci)] <- v
  out[cbind(ci, ri)] <- v

  return(out)
}

#'@title Calculate matrix of error correlations using p-value threshold method.
#'@param B_hat Matrix of effect size estimates
#'@param S_hat Matrix of standard errors
#'@param p_val_thresh P-value threshold. Variants with p-value greater than p_val_thresh are treated as null.
#'@param return_cor Return matrix as correlation matrix (apply cov2cor), recommended
#'@param make_well_conditioned Project matrix to nearest well conditioned positive definite
#'matrix using Matrix::nearPD
#'@param cond_num Condition number if using make_well_conditioned
#'@param correct_truncation If TRUE (default), account for selecting variants with p-values above the
#'threshold when estimating correlations and variances (see Details). If FALSE, use the sample correlation
#'of the selected z-scores.
#'@details Variants with p-value above p_val_thresh are assumed to have no true effect, so their z-scores
#'(B_hat/S_hat) reflect only estimation error. Only these variants are used: for each trait, variants
#'with |z| < c where c = qnorm(1 - p_val_thresh/2), and for each pair of traits, variants with
#'|z| < c for both traits.
#'
#'Selecting on |z| < c makes the selected z-scores look less variable and less correlated than the
#'errors really are. With correct_truncation = TRUE, the z-scores of null variants for a pair of traits are
#'modeled as bivariate normal with mean zero, standard deviations s_1, s_2 and correlation r, truncated to
#'the square |z_1| < c, |z_2| < c. Each s_j is estimated by maximum likelihood under the univariate
#'truncated normal model using the variants with |z_j| < c, and each r by maximum likelihood under the
#'truncated bivariate normal model with s_1 and s_2 fixed. With return_cor = FALSE, the returned
#'covariance matrix has s_j^2 on the diagonal.
#'
#'With correct_truncation = FALSE, the diagonal of the covariance matrix is 1 and the
#'off-diagonal elements are the sample correlations of the selected z-scores.
#'@return A traits by traits matrix of nuisance correlations (or covariances, if return_cor = FALSE).
#'@export
R_pt <- function(B_hat, S_hat, p_val_thresh = 0.05, return_cor = TRUE,
                 make_well_conditioned = TRUE, cond_num = 1e5,
                 correct_truncation = TRUE){
  ntrait <- ncol(B_hat)
  nvar <- nrow(B_hat)
  stopifnot(nrow(S_hat) == nvar & ncol(S_hat)==ntrait)
  if(!(length(p_val_thresh) == 1 && p_val_thresh > 0 && p_val_thresh < 1)){
    stop("p_val_thresh must be a single number between 0 and 1.")
  }

  A <- B_hat/S_hat
  c_thresh <- qnorm(1 - p_val_thresh/2)
  keep <- abs(A) < c_thresh
  keep[is.na(keep)] <- FALSE

  if(correct_truncation){
    s <- sapply(seq(ntrait), function(j){
      trunc_norm_sd(A[keep[, j], j], c_thresh)
    })
  }else{
    s <- rep(1, ntrait)
  }

  R <- diag(ntrait)
  for(i in seq_len(ntrait - 1)){
    for(j in (i + 1):ntrait){
      ix <- which(keep[, i] & keep[, j])
      if(length(ix) < 3){
        stop("Fewer than 3 variants have p-values above p_val_thresh for both trait ", i, " and trait ", j, ".")
      }
      if(correct_truncation){
        r <- trunc_bvn_cor(A[ix, i]/s[i], A[ix, j]/s[j], c_thresh/s[i], c_thresh/s[j])
      }else{
        r <- cor(A[ix, i], A[ix, j])
      }
      R[i, j] <- R[j, i] <- r
    }
  }
  R <- R*outer(s, s) # covariance matrix
  dimnames(R) <- list(colnames(B_hat), colnames(B_hat))

  if(make_well_conditioned & !return_cor){
    R <- Matrix::nearPD(R, corr = FALSE, keepDiag = TRUE,
                         posd.tol = 1/cond_num)$mat
    R <- as.matrix(R)
  }else if(make_well_conditioned){
    R <- Matrix::nearPD(cov2cor(R), corr = TRUE,
                         posd.tol = 1/cond_num)$mat
    R <- as.matrix(R)
  }else if(return_cor){
    R <- cov2cor(R)
  }
  return(R)
}

## Maximum likelihood estimate of s for x ~ N(0, s^2) truncated to |x| < c.
trunc_norm_sd <- function(x, c){
  n <- length(x)
  if(n < 3) stop("Fewer than 3 variants have p-values above p_val_thresh for some trait.")
  sxx <- sum(x^2)
  negll <- function(log_s){
    s <- exp(log_s)
    n*log(s) + sxx/(2*s^2) + n*log(2*pnorm(c/s) - 1)
  }
  ## x^2 < c^2 for all observations, so the MLE is bounded; search a wide range on the log scale
  exp(optimize(negll, interval = log(c(0.05, 20)))$minimum)
}

## P(|U| < a1, |V| < a2) for (U, V) standard bivariate normal with correlation r
bvn_square_prob <- function(r, a1, a2){
  sd_c <- sqrt(1 - r^2)
  integrate(function(t){
    dnorm(t)*(pnorm((a2 - r*t)/sd_c) - pnorm((-a2 - r*t)/sd_c))
  }, lower = -a1, upper = a1, rel.tol = 1e-10)$value
}

## Maximum likelihood estimate of the correlation r for (u, v) standard bivariate normal with
## correlation r, truncated to |u| < a1, |v| < a2.
trunc_bvn_cor <- function(u, v, a1, a2){
  n <- length(u)
  suu <- sum(u^2); svv <- sum(v^2); suv <- sum(u*v)
  negll <- function(r){
    q <- 1 - r^2
    n*0.5*log(q) + (suu - 2*r*suv + svv)/(2*q) + n*log(bvn_square_prob(r, a1, a2))
  }
  optimize(negll, interval = c(-0.999, 0.999), tol = 1e-8)$minimum
}
