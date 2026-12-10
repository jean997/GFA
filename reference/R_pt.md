# Calculate matrix of error correlations using p-value threshold method.

Calculate matrix of error correlations using p-value threshold method.

## Usage

``` r
R_pt(
  B_hat,
  S_hat,
  p_val_thresh = 0.05,
  return_cor = TRUE,
  make_well_conditioned = TRUE,
  cond_num = 1e+05,
  correct_truncation = TRUE
)
```

## Arguments

- B_hat:

  Matrix of effect size estimates

- S_hat:

  Matrix of standard errors

- p_val_thresh:

  P-value threshold. Variants with p-value greater than p_val_thresh are
  treated as null.

- return_cor:

  Return matrix as correlation matrix (apply cov2cor), recommended

- make_well_conditioned:

  Project matrix to nearest well conditioned positive definite matrix
  using Matrix::nearPD

- cond_num:

  Condition number if using make_well_conditioned

- correct_truncation:

  If TRUE (default), account for selecting variants with p-values above
  the threshold when estimating correlations and variances (see
  Details). If FALSE, use the sample correlation of the selected
  z-scores.

## Value

A traits by traits matrix of nuisance correlations (or covariances, if
return_cor = FALSE).

## Details

Variants with p-value above p_val_thresh are assumed to have no true
effect, so their z-scores (B_hat/S_hat) reflect only estimation error.
Only these variants are used: for each trait, variants with \|z\| \< c
where c = qnorm(1 - p_val_thresh/2), and for each pair of traits,
variants with \|z\| \< c for both traits.

Selecting on \|z\| \< c makes the selected z-scores look less variable
and less correlated than the errors really are. With correct_truncation
= TRUE, the z-scores of null variants for a pair of traits are modeled
as bivariate normal with mean zero, standard deviations s_1, s_2 and
correlation r, truncated to the square \|z_1\| \< c, \|z_2\| \< c. Each
s_j is estimated by maximum likelihood under the univariate truncated
normal model using the variants with \|z_j\| \< c, and each r by maximum
likelihood under the truncated bivariate normal model with s_1 and s_2
fixed. With return_cor = FALSE, the returned covariance matrix has s_j^2
on the diagonal.

With correct_truncation = FALSE, the diagonal of the covariance matrix
is 1 and the off-diagonal elements are the sample correlations of the
selected z-scores.
