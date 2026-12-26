# Augment user-supplied data with fitted values and residuals from a betwfe fit

Same shape as
[`augment.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/augment.fetwfe.md),
dispatched on class `"betwfe"`.

## Usage

``` r
# S3 method for class 'betwfe'
augment(x, data, ...)
```

## Arguments

- x:

  An object of class `"betwfe"`.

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

See
[`augment.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/augment.fetwfe.md).

## Examples

``` r
if (FALSE) { # \dontrun{
  sim <- simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5,
                               eff_size = 2),
                      N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
  res <- betwfeWithSimulatedData(sim)
  broom::augment(res, data = sim$pdata)
} # }
```
