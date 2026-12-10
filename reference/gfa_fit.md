# Genetic Factor Analysis

Genetic Factor Analysis

## Usage

``` r
gfa_fit(
  Z_hat = NULL,
  N = NULL,
  N_case = NULL,
  pop_prev = NULL,
  B_hat = NULL,
  S = NULL,
  R = NULL,
  params = gfa_default_parameters(),
  wrapup = TRUE,
  single_check = TRUE,
  F_init = NULL,
  fix_F = FALSE,
  freeze_F = FALSE
)
```

## Arguments

- Z_hat:

  A matrix of z-scores with rows for variants and columns for traits.

- N:

  Vector of sample sizes length equal to number of traits. If not
  provided, N will default to the vector of 1's and the factor matrix
  will be returned on the "z-score scale".

- N_case:

  If all traits are continuous, omit this option. If some traits are
  binary, N_case should be a vector with length equal to number of
  traits. Values should be NA for continuous traits or the number of
  cases for binary traits.

- pop_prev:

  If all traits are continuous, omit this option. If some traits are
  binary, pop_prev should be a vector with length equal to number of
  traits. Values should be NA for continuous traits or the population
  prevalence for binary traits.

- B_hat:

  A matrix of GWAS effect estimates. B_hat is an alternative to Z_hat
  (only provide one of these). If using B_hat, you must also provide S.

- S:

  If using B_hat, provide the corresponding matrix of standard errors.

- R:

  Estimated residual correlation matrix. This can be produced for
  example using R_ldsc or R_pt.

- params:

  List of parameters. For most users this can be left at the default
  values. See Details.

- wrapup:

  If FALSE, GFA will not perform wrap-up steps. Advanced option used for
  debugging.

- F_init:

  Initial estimate of F (optional). A matrix with one row per trait (in
  the same order as the columns of Z_hat or B_hat) and one column per
  factor, on the same scale as the returned F_hat (see Details).

- fix_F, freeze_F:

  Options for fixing F at initialization. See Details.

## Value

A list with elements L_hat and F_hat for estimated variant-factor and
factor-trait effects, gfa_pve which contains the proportion of
heritability explained by each factor, and some other objects useful
internally.

## Details

You can fit GFA using two types of data. Either supply Z_hat and N or
supply B_hat and S. In either case, GFA will be fit with z-scores as
inputs and factors will be scaled to the standardized trait scale or the
liability scale for binary traits. If you supply B_hat and S, GFA will
guess the scaling factors by computing the median of the ratio of each
trait's standard errors compared with the first trait's standard errors.
If you used B_hat/S and there are some binary traits, you only need to
supply pop_prev. If you use Z_hat/N and there are some binary traits,
you must supply both N_case and pop_prev. We recommend using the Z_hat/N
option if sample sizes are available.

The params list includes the following elements which can be modified.
Most users will not need to modify any of these, except possibly
\`max_iter\`.

kmax: Maximum number of factors added by the greedy search. Defaults to
twice the number of traits. If kmax = 0, no factors are added by the
greedy search. The fit then contains only the factors in F_init (if
supplied), single-trait factors (if single_check = TRUE) and the fixed
factors for R.

cond_num: Maximum allowable condition number for R. Defaults to 1000.

max_iter: Maximum number of iterations. Defaults to 1000.

extrapolate: Passed to flashier, defaults to TRUE

ebnm_fn_F and ebnm_fn_L: Prior families for factors and loadings.
Defaults to point-normal.

init_fn: Flashier initialization function.

F_init should be supplied on the same scale as F_hat: the standardized
trait (or liability) scale if Z_hat and N are given, the natural trait
scale if B_hat and S are given, or the z-score scale if Z_hat is given
without N. For example, F_hat from a previous GFA fit can be passed
directly. Only the direction of each column matters, since columns of F
are only identified up to scaling.

fix_F and freeze_F provide different ways to fix initial estimates. If
fix_F is TRUE, the factors supplied to F_init will not be updated.
However, GFA will be allowed to add additional factors to the final fit.
If freeze_F is TRUE, GFA will not add additional multi-trait factors and
the multi-trait factors in F_hat will be equal to F_init up to column
scaling constants (factors whose loadings are estimated to be zero are
removed). In both cases, the fixed factors are the first columns of
F_hat, and the number of fixed factors remaining in the fit is returned
as num_est_fixed. Single-trait factors are still added when freeze_F is
TRUE. These capture trait-specific effects (part of the Theta term in
the GFA model) and are returned separately in F_hat_single.

The returned object will be a list with the following elements: F_hat
(factor estimate), L_hat (loadings estimate), F_hat_single (the columns
of F_hat corresponding to single trait factors), F_hat_multi (the
columns of F corresponding to multi-trait factors), fit (a flashier
object), scale (the scaling factor used), method (internal method type).
If there are more than zero multi-trait or single-trait factors, the
object will also include gfa_pve which includes genet_var (the total
variance explained by the set of variants used in estimation), pve,
pve_single and pve_theta. pve is a traits by multi-trait factors matrix
(columns matching F_hat) whose (i,j) element gives the proportion of
trait i heritability explained by factor j. pve_single is a traits by
single-trait factors matrix (columns matching F_hat_single), and
pve_theta is the proportion of each trait's heritability explained by
the trait-specific term (theta) that is not captured by a single-trait
factor. For each trait, rowSums(pve) + rowSums(pve_single) + pve_theta =
1.

To compute credible intervals for pve, see gfa_intervals(). To compute
GLS estimates of factor loadings see gfa_loadings_gls().
