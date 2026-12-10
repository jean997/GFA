# Backfit an existing GFA fit for more iterations

Backfit an existing GFA fit for more iterations

## Usage

``` r
gfa_rebackfit(gfa_fit, params = gfa_fit$params, single_check = TRUE)
```

## Arguments

- gfa_fit:

  A GFA fit produced by gfa_fit (or gfa_rebackfit).

- params:

  List of parameters. Defaults to the parameters used for gfa_fit.

- single_check:

  If TRUE, check for new single-trait factors after backfitting and add
  single-trait factors for any traits that do not have one, as in
  gfa_fit.

## Value

A GFA fit object.

## Details

Useful when gfa_fit stopped because it reached the maximum number of
iterations. Existing single-trait, error, and fixed (F_init with
fix_F/freeze_F) factors keep their roles, and the same wrap-up steps as
gfa_fit are run after backfitting.
