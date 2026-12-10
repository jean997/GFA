# Remove duplicated factors

Remove duplicated factors

## Usage

``` r
gfa_duplicate_check(fit, dim = 2, check_thresh = 0.5, F_compare = NULL)
```

## Arguments

- fit:

  A flash object.

- dim:

  Dimension to check (2 for factors, 1 for loadings).

- check_thresh:

  Two columns are considered potential duplicates if the absolute value
  of their normalized inner product (cosine similarity) exceeds
  check_thresh.

- F_compare:

  Optional matrix of fixed columns (e.g. the fixed columns of F_init)
  with the same number of rows as fit\$F_pm (or fit\$L_pm if dim = 1).
  Estimated (non-fixed) columns that are potential duplicates of any
  column of F_compare are also candidates for removal.

## Value

A flash object.

## Details

Only estimated (non-fixed) factors are ever removed. Candidates are the
smaller-norm member of each pair of potentially duplicated estimated
columns and any estimated column that is a potential duplicate of a
column of F_compare. Candidates are tried in order of decreasing
similarity: each is removed, the fit is backfit, and the removal is kept
if the ELBO increases. After a removal, the check is repeated on the new
fit.
