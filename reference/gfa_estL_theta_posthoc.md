# Posterior means and variances of the GFA signal for new (or existing) variants

Posterior means and variances of the GFA signal for new (or existing)
variants

## Usage

``` r
gfa_estL_theta_posthoc(
  Y,
  fit,
  tol = 1e-05,
  include_F_var = TRUE,
  whiten = FALSE
)
```

## Arguments

- Y:

  Matrix of z-scores (variants by traits), on the same scale and with
  the same traits in the same order as the data used to produce \`fit\`.

- fit:

  A GFA fit produced by gfa_fit.

- tol:

  Tolerance passed to flash_backfit when estimating loadings for Y.

- include_F_var:

  If TRUE, posterior uncertainty in the estimated factors (from the
  original fit) is added to the variance of LF^T. Loadings for Y are
  always estimated conditional on the posterior mean of F.

- whiten:

  If TRUE, the error factors and theta are integrated out before
  estimating the loadings of the signal factors (see Details). If FALSE
  (the default), the loadings of the signal and error factors are
  estimated together under the mean field flash posterior.

## Value

A list with elements: H_pm and H_single_pm (posterior means of the
multi-trait and single-trait components of LF^T), theta_pm (posterior
mean of theta), Y_pm (posterior mean of the signal B = LF^T + theta),
V_H_multi, V_H_single, V_theta, V_Y (corresponding marginal posterior
variances), R (residual Y - E\[LF^T\] including error factors), s_theta
(prior sd of theta for each trait) and whiten. All values are on the
z-score scale.

## Details

GFA models z-scores for variant i as Y_i = F L_i + theta_i + E_i, with
theta_i ~ N(0, D_theta) (D_theta diagonal) and E_i ~ N(0, Sigma_E).
Sigma_E = F_err F_err^T + s_e^2 I, where F_err are the fixed "error"
factors and s_e^2 is the fixed residual variance used when fitting.

The signal is B_i = F L_i + theta_i, where F L_i includes both
multi-trait and single-trait factors. Loadings for the signal factors
are estimated by refitting flash with F and all priors fixed. Then,
using p(L, theta \| Y) = q(L) p(theta \| L, Y), where theta_i \| L_i,
Y_i ~ N(G (Y_i - F L_i), D_theta - G D_theta), G = D_theta (D_theta +
Sigma_E)^-1, the posterior of B_i has E\[B_i\] = (I - G) E\[F L_i\] + G
Y_i and Var\[B_i\] = D_theta - G D_theta + (I - G) Cov(F L_i) (I - G)^T.
Cov(F L_i) is computed under the (mean field) flash posterior, so
posterior variances may be somewhat too small.

With \`whiten = FALSE\`, q(L) is obtained by refitting flash with all
factors, including the error factors, so the loadings on the signal and
error factors are treated as independent. When a signal factor is close
to collinear with an error factor this can substantially underestimate
the posterior variance of the signal loadings (and distort their
posterior means). With \`whiten = TRUE\`, the error factor loadings,
theta and E are integrated out exactly, giving Y_i \| L_i ~ N(F_sig L_i,
Omega) with Omega = Sigma_E + D_theta. The data and signal factors are
whitened by Omega and q(L) is obtained by refitting flash with only the
signal factors and independent unit-variance noise. The posterior is
then mean field only across signal factors. In both cases the priors on
the loadings are fixed at their values in \`fit\`.

Note that V_Y is not equal to V_H_multi + V_H_single + V_theta because
the posteriors of LF^T and theta are negatively correlated.
