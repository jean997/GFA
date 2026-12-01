
## Proportion of heritability explained, from the posterior means of a GFA fit.
## Factors are ordered estimated (multi-trait), single-trait, error. Returns a list with
## genet_var (total genetic variance for each trait: multi-trait and single-trait factors plus theta),
## pve (traits x multi-trait factors), pve_single (traits x single-trait factors, columns matching
## F_hat_single) and pve_theta (proportion explained by the trait-specific theta term). For each trait,
## rowSums(pve) + rowSums(pve_single) + pve_theta = 1.
pve2 <- function(gfa_fit, error_ix = NULL){

  ef2 <- flashier:::get.EF2(gfa_fit$fit$flash_fit)
  k <- ncol(ef2[[1]])
  p <- nrow(ef2[[2]])
  n <- nrow(ef2[[1]])

  gvar_theta <- pve_gvar_theta(gfa_fit, n, p)

  sig_ix <- seq_len(k)
  if(length(error_ix) > 0){
    sig_ix <- sig_ix[-error_ix]
  }
  n_single <- if(is.null(gfa_fit$num_single)) 0 else gfa_fit$num_single

  sj <- matrix(0, nrow = p, ncol = length(sig_ix))
  for(j in seq_along(sig_ix)){
    kk <- sig_ix[j]
    Vk <- flashier:::lowrank.expand(list(ef2[[1]][,kk,drop = F], ef2[[2]][,kk, drop = F])) ## total effects on z-score scale
    ## standardized effect scale total variance
    sj[, j] <- colSums(Vk)/(gfa_fit$scale^2)
  }
  return(split_pve(sj, n_est = length(sig_ix) - n_single, n_single = n_single, gvar_theta = gvar_theta))
}

## Genetic variance of each trait explained by theta, on the standardized trait scale.
pve_gvar_theta <- function(gfa_fit, n, p){
  tau <- flashier:::get.tau(gfa_fit$fit$flash_fit)
  if(inherits(tau, "matrix")){
    stopifnot(nrow(tau) == n & ncol(tau) == p) # should never fail
    S2 <- gfa_fit$fit$flash_fit$given.S2
    gvar_theta <- (colSums(1/tau) - colSums(S2))/gfa_fit$scale^2
  }else{
    stopifnot(length(tau) == p) # this should never fail
    # error component of tau
    fixed_tau <- flash_fit_get_fixed_tau(gfa_fit$fit$flash_fit)
    est_tau <- 1/((1/tau) - (1/fixed_tau))
    gvar_theta <- (n/est_tau)/(gfa_fit$scale^2)
  }
  return(gvar_theta)
}

## Split the variance explained by each signal factor (sj: traits x factors, multi-trait factors
## first, then single-trait factors) into proportions of the total genetic variance.
split_pve <- function(sj, n_est, n_single, gvar_theta){
  p <- nrow(sj)
  stopifnot(ncol(sj) == n_est + n_single)
  genet_var <- rowSums(sj) + gvar_theta
  pve_all <- sj/genet_var
  list(genet_var = genet_var,
       pve = pve_all[, seq_len(n_est), drop = FALSE],
       pve_single = pve_all[, n_est + seq_len(n_single), drop = FALSE],
       pve_theta = gvar_theta/genet_var)
}

### PVE calculation notes:
#
## We fit
## Zhat = Bhatstd*S = L ( S F)^T + Theta S + E_s
## where S is diagonal matrix of scales.
## For continuous trait, the scale is sqrt(N)
## Bhatstd gives effect estimates on the sd(Y)/sd(G) scale.
##
## For the noR case, elements of E_s are independent standard normal.
## for the fixed factors case, E_s = Eprime + AW where W are fixed factors
##
## The genetic variance of trait j explained by factor k is
##  sum_i (L_{i,k} F_{j,k})^2. The posterior expected value of this is given by
# Vk <- flashier:::lowrank.expand(list(ef2[[1]][,k,drop = F], ef2[[2]][,k, drop = F])) ## total effects on z-score scale
# colSums(Vk)/(gfa_fit$scale^2) ## This has length p
##
## The genetic variance explained by theta is stored in the tau object.
## (1/tau) = colSums(theta_s^2)/n + colSums(Eprime^2)/n
## colSums(Eprime^2)/n = 1/fixed_tau (= 1 noR or lambda_min for fixed_factors)
## Therefore, the genetic variance explained by tau is
## n((1/tau) - (1/fixed_tau)) = colSums(theta_s^2)
## n((1/tau) - (1/fixed_tau))/scale^2 = colSums(theta^2)
## This is given in gvar_theta
## so total genetic variance for trait j is rowSums(sj) + gvar_theta

## The input sample has already been scaled to match L_hat and F_hat
pve_from_sample <- function(gfa_fit, samp){

  k <- ncol(samp[["L"]])
  p <- nrow(samp[["F"]])
  n <- nrow(samp[["L"]])

  gvar_theta <- pve_gvar_theta(gfa_fit, n, p)

  ## roles of factors: estimated (including any fixed at F_init), single-trait, error
  n_single <- if(is.null(gfa_fit$num_single)) 0 else gfa_fit$num_single
  n_est <- k - n_single - length(gfa_fit$error_ix)
  sig_ix <- seq_len(n_est + n_single)

  sj <- matrix(0, nrow = p, ncol = length(sig_ix))
  for(j in seq_along(sig_ix)){
    kk <- sig_ix[j]
    Vk <- flashier:::lowrank.expand(list((samp[["L"]][,kk,drop = F])^2, (samp[["F"]][,kk, drop = F])^2)) ## total effects on z-score scale
    ## standardized effect scale total variance
    sj[, j] <- colSums(Vk) #/(gfa_fit$scale^2) not needed because sample is already scaled
  }
  return(split_pve(sj, n_est = n_est, n_single = n_single, gvar_theta = gvar_theta))
}
