# Estimate loadings for a new set of variants with factors fixed

Estimate loadings for a new set of variants with factors fixed

## Usage

``` r
gfa_estL_posthoc(Y, fit, tol = 1e-05, whiten = FALSE)
```

## Arguments

- Y:

  Matrix of z-scores (variants by traits), on the same scale and with
  the same traits in the same order as the data used to produce \`fit\`.

- fit:

  A GFA fit produced by gfa_fit.

- tol:

  Tolerance passed to flash_backfit.

- whiten:

  If TRUE, the error factors and the trait-specific (theta) variance are
  integrated out before estimating the loadings of the multi-trait and
  single-trait factors. See
  [`gfa_estL_theta_posthoc`](https://jean997.github.io/GFA/reference/gfa_estL_theta_posthoc.md)
  for details.

## Value

A GFA fit object (as returned by gfa_wrapup) for Y. In addition to the
usual elements, it contains L_hat_psd, the posterior standard deviations
of the multi-trait loadings on the same scale as L_hat, and whiten.

## Details

Loadings are estimated by refitting flash with all factors (including
single-trait and error factors) fixed at their posterior means from
\`fit\` and with the priors on the loadings fixed at the priors
estimated in \`fit\`.

With \`whiten = TRUE\`, the returned \`fit\` element is the flash fit to
the whitened data, which contains only the multi-trait and single-trait
factors (in whitened coordinates), so \`error_ix\` is empty. \`L_hat\`,
\`L_hat_psd\`, \`F_hat\`, \`F_hat_single\` and \`gfa_pve\` are on the
same scales as with \`whiten = FALSE\`. As with \`whiten = FALSE\`,
\`gfa_pve\$genet_var\` does not include the trait-specific (theta)
variance, so \`gfa_pve\$pve_theta\` is zero.
