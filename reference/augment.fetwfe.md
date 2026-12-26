# Augment user-supplied data with fitted values and residuals from a fetwfe fit

Computes
`.fitted = as.vector(X_ints %*% beta_hat) - sum(colMeans(X_ints) * beta_hat) + x$y_mean`
and `.resid = data[[x$response_col_name]] - .fitted`, then column-binds
those two columns onto the aligned panel. Because each estimator
internally centers `y` and fits against column-centered predictors while
storing the uncentered design matrix `X_ints`, subtracting
`sum(colMeans(X_ints) * beta_hat)` restores the fitted intercept on the
original-response scale.

## Usage

``` r
# S3 method for class 'fetwfe'
augment(x, data, ...)
```

## Arguments

- x:

  An object of class `"fetwfe"`.

- data:

  A panel `data.frame` (or subclass such as a `tibble`, coerced via
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)) in any
  row order, containing the numeric response column
  (`x$response_col_name`), character `x$unit_var` (no `NA`), integer
  `x$time_var` (no `NA`), and — when `nrow(data)` exceeds the fitted
  design so periods or first-period-treated units must be auto-trimmed —
  0/1 integer `x$treatment`. After any auto-trimming, `data` must form a
  balanced `x$N` by `x$T` panel with unique `(unit, time)` rows.

- ...:

  Unused.

## Value

A plain `data.frame` containing the aligned panel (sorted ascending by
`(unit, time)`, auto-trimmed rows dropped) with two extra numeric
columns: `.fitted` and `.resid`.

## Details

`data` is auto-handled to match the fitted design: `data.frame`
subclasses (such as a `tibble` / `tbl_df`) are coerced via
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) so a
plain `data.frame` is returned, a panel with no never-treated units is
truncated as at fit time (periods at or after the latest cohort's start
are dropped, with a warning; see `allow_no_never_treated` in
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)),
any first-period-treated units (whose treatment effect cannot be
identified by the estimator) are auto-trimmed via `idCohorts()`, rows
are sorted ascending by `(unit, time)`, and the resulting panel is
verified to be balanced with `x$N` unique units, `x$T` unique periods,
and no duplicate `(unit, time)` rows.

## Examples

``` r
if (FALSE) { # \dontrun{
  sim <- simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5,
                               eff_size = 2),
                      N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
  res <- fetwfeWithSimulatedData(sim)
  broom::augment(res, data = sim$pdata)
} # }
```
