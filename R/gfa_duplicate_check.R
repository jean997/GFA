#'@title Remove duplicated factors
#'@param fit A flash object.
#'@param dim Dimension to check (2 for factors, 1 for loadings).
#'@param check_thresh Two columns are considered potential duplicates if the absolute value
#'of their normalized inner product (cosine similarity) exceeds check_thresh.
#'@param F_compare Optional matrix of fixed columns (e.g. the fixed columns of F_init) with the same
#'number of rows as fit$F_pm (or fit$L_pm if dim = 1). Estimated (non-fixed) columns that are potential
#'duplicates of any column of F_compare are also candidates for removal.
#'@details Only estimated (non-fixed) factors are ever removed. Candidates are the smaller-norm member of each
#'pair of potentially duplicated estimated columns and any estimated column that is a potential duplicate of a
#'column of F_compare. Candidates are tried in order of decreasing similarity: each is removed, the fit is
#'backfit, and the removal is kept if the ELBO increases. After a removal, the check is repeated on the new fit.
#'@return A flash object.
#'@export
gfa_duplicate_check <- function(fit, dim = 2, check_thresh = 0.5, F_compare = NULL){
  if(!dim %in% c(1, 2)) stop("dim must be 1 or 2 in gfa_duplicate_check.\n")
  done <- FALSE
  while(!done){
    if(dim == 2){
      D <- fit$F_pm
    }else{
      D <- fit$L_pm
    }
    if(is.null(D) || ncol(D) == 0) break

    fix_ix <- my_flash_get_fixed_idx(fit)
    fixed_dim_ix <- if(dim == 2) fix_ix$factors else fix_ix$loadings
    free_ix <- setdiff(seq_len(ncol(D)), fixed_dim_ix)
    if(length(free_ix) == 0) break

    Dn <- norm_cols(D[, free_ix, drop = FALSE])

    ## candidates for removal: (index in fit, similarity)
    cand_ix <- c()
    cand_val <- c()

    ## duplicates among estimated columns: remove the one with smaller norm
    if(length(free_ix) > 1){
      d <- abs(crossprod(Dn$A))
      d[lower.tri(d, diag = TRUE)] <- 0
      pairs <- which(d > check_thresh, arr.ind = TRUE)
      for(r in seq_len(nrow(pairs))){
        a <- pairs[r, 1]; b <- pairs[r, 2]
        rm <- if(Dn$w[a] < Dn$w[b]) a else b
        cand_ix <- c(cand_ix, free_ix[rm])
        cand_val <- c(cand_val, d[a, b])
      }
    }

    ## duplicates of fixed columns: remove the estimated column
    if(!is.null(F_compare) && ncol(F_compare) > 0){
      if(nrow(F_compare) != nrow(D)) stop("F_compare must have ", nrow(D), " rows.")
      dc <- abs(crossprod(Dn$A, norm_cols(F_compare)$A))
      maxc <- apply(dc, 1, max, na.rm = TRUE)
      hit <- which(maxc > check_thresh)
      cand_ix <- c(cand_ix, free_ix[hit])
      cand_val <- c(cand_val, maxc[hit])
    }

    if(length(cand_ix) == 0) break

    o <- order(-cand_val)
    cand_ix <- cand_ix[o]
    cand_val <- cand_val[o]
    keep <- !duplicated(cand_ix)
    cand_ix <- cand_ix[keep]
    cand_val <- cand_val[keep]

    removed <- FALSE
    for(j in seq_along(cand_ix)){
      i <- cand_ix[j]
      fit_rem <- flash_factors_remove(fit, kset = i) %>% flash_backfit()
      if(fit_rem$elbo > fit$elbo){
        message("Removing factor ", i, " (potential duplicate, similarity ", round(cand_val[j], 3), ")")
        fit <- fit_rem
        ## remove estimated factors that became zero (fixed factors are left for role-aware nullchecks)
        fix_now <- my_flash_get_fixed_idx(fit)
        fixed_now <- if(dim == 2) fix_now$factors else fix_now$loadings
        zero_ix <- setdiff(which(fit$flash_fit$is.zero), fixed_now)
        if(length(zero_ix) > 0){
          fit <- flash_factors_remove(fit, kset = zero_ix)
        }
        removed <- TRUE
        break
      }else{
        message("Not removing factor ", i, " (potential duplicate, similarity ", round(cand_val[j], 3), ")")
      }
    }
    if(!removed) done <- TRUE
  }
  return(fit)
}
