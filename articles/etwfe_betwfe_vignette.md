# Comparison Estimators: ETWFE and BETWFE

``` r

library(fetwfe)
```

## Introduction

[fetwfe](https://gregfaletto.github.io/fetwfePackage/) exports
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
as its main estimator for difference-in-differences with staggered
adoption. It also includes comparison baselines, including the two we’ll
walk through here:

- **[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)**—Wooldridge-style
  extended two-way fixed effects estimated by unpenalized OLS.
- **[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)**—ETWFE
  with a bridge penalty, like
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  without the fusion transformation.

We’ll run both on simulated data so we can check each estimator against
the known true treatment effects.

If you’re looking for background on staggered adoption and a real-data
example of
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
see
[`vignette("fetwfe", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/fetwfe.md).
For details on the simulation functions used below, see
[`vignette("simulation_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/simulation_vignette.md).
For full methodological details, see [Faletto
(2025)](https://arxiv.org/abs/2312.05985).

All three estimators
([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md))
share the same data and inference arguments. Once you know
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
switching to another estimator is mostly a matter of changing the
function name.
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
drops the regularization, fusion, and GLS arguments (`q`, `lambda.max`,
`lambda.min`, `nlambda`, `lambda_selection`, `cv_folds`, `cv_seed`,
`fusion_structure`, `fusion_matrix`, and `gls`), and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
drops `fusion_structure`, `fusion_matrix`, and `gls`. Below we’ll use
the `*WithSimulatedData()` wrappers to keep the code short.

## Simulating panel data

We’ll generate a panel with
[`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
and
[`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md),
just as in
[`vignette("simulation_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/simulation_vignette.md).
We pick enough units per cohort that
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
won’t hit rank deficiency, and enough density in the true coefficients
that
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)’s
bridge penalty shrinks estimates without zeroing everything out:

``` r

sim_coefs <- genCoefs(
  G         = 3,
  T         = 6,
  d         = 2,
  density   = 0.5,
  eff_size  = 2,
  seed      = 20260510
)

sim_data <- simulateData(
  sim_coefs,
  N            = 120,
  sig_eps_sq   = 1,
  sig_eps_c_sq = 1,
  seed         = 20260510
)

# True treatment effects (we'll compare estimator output to these):
true_tes <- getTes(sim_coefs)
cat("True overall ATT:", true_tes$att_true, "\n")
#> True overall ATT: 3.877778

print(true_tes$actual_cohort_tes)
#> [1] 4.800000 3.500000 3.333333
```

## `etwfe()`: extended TWFE without a penalty

[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
implements the Wooldridge-style extended two-way fixed effects estimator
using cohort-by-time dummy interactions fit by OLS with no
regularization. Under the model’s assumptions, it gives unbiased point
estimates and asymptotically valid standard errors. The downside
compared to
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
is variance. Without a fusion penalty, estimates can be noisy when there
are many parameters. Under the default `add_ridge = FALSE`,
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
also errors out if any cohort has fewer than `d + 1` units. (If you set
`add_ridge = TRUE`, it warns instead of erroring and returns point
estimates with `NA` standard errors.)

``` r

res_etwfe <- etwfeWithSimulatedData(sim_data)

summary(res_etwfe)
#> Summary of Extended Two-Way Fixed Effects
#> ========================================
#> 
#> Overall ATT: 3.8899  (SE = 0.1791, p = 1.498e-104, 95% CI = [3.5388, 4.2410])
#> 
#> CATT (preview) [simultaneous 95% CI]:
#>  cohort estimate        se   ci_low  ci_high      p_value
#>       2 4.658986 0.2422635 4.083908 5.234063 2.034096e-82
#>       3 3.773047 0.2080983 3.279070 4.267023 1.811603e-73
#>       4 3.104032 0.2240861 2.572104 3.635960 1.237808e-43
#> 
#> Event Study (preview) [simultaneous 95% CI]:
#>  event_time n_cohorts estimate        se   ci_low  ci_high      p_value
#>           0         3 3.368180 0.1994002 2.865330 3.871030 5.191193e-64
#>           1         3 3.855024 0.1926492 3.369199 4.340850 4.453268e-89
#>           2         3 3.447353 0.2684186 2.770452 4.124255 9.391175e-38
#>           3         2 5.046964 0.2749486 4.353595 5.740333 2.954337e-75
#>           4         1 5.864494 0.3432443 4.998895 6.730092 1.903702e-65
#> 
#> Model Details:
#>   Units (N)           : 120
#>   Time periods (T)    : 6
#>   Treated cohorts (G) : 3
#>   Covariates (d)      : 2
#>   Features (p)        : 62
```

Let’s compare the estimated overall ATT to the truth:

``` r

cat("True ATT:     ", true_tes$att_true, "\n")
#> True ATT:      3.877778
cat("Estimated ATT:", res_etwfe$att_hat, "\n")
#> Estimated ATT: 3.88994
cat("Squared error:", (res_etwfe$att_hat - true_tes$att_true)^2, "\n")
#> Squared error: 0.0001479292
```

## `betwfe()`: ETWFE with a bridge penalty

[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
adds an $`L_q`$ bridge penalty on top of
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md).
That trades a bit of bias for lower variance, using the same
regularization idea as
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
without the fusion transformation—so you can think of
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
as
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
minus fusion.

``` r

res_betwfe <- betwfeWithSimulatedData(sim_data)

summary(res_betwfe)
#> Summary of Bridge-Penalized Extended Two-Way Fixed Effects
#> ==========================================================
#> 
#> Overall ATT: 3.7968  (SE = 0.1375, p = 9.886e-168, 95% CI = [3.5272, 4.0664])
#> Selected: TRUE
#> 
#> CATT (preview) [simultaneous 95% CI]:
#>  cohort estimate        se   ci_low  ci_high       p_value selected
#>       2 4.498895 0.1823152 4.064118 4.933671 1.914004e-134     TRUE
#>       3 3.692508 0.1845872 3.252314 4.132703  5.068274e-89     TRUE
#>       4 3.076798 0.2014584 2.596370 3.557227  1.163933e-52     TRUE
#> 
#> Event Study (preview) [simultaneous 95% CI]:
#>  event_time n_cohorts estimate        se   ci_low  ci_high       p_value
#>           0         3 3.276101 0.1871952 2.798837 3.753366  1.407975e-68
#>           1         3 3.727405 0.1723928 3.287880 4.166929 1.125703e-103
#>           2         3 3.350116 0.2311112 2.760886 3.939347  1.290050e-47
#>           3         2 4.940002 0.2165696 4.387846 5.492157 3.629359e-115
#>           4         1 5.778623 0.2320470 5.187007 6.370239 6.935036e-137
#> 
#> Model Details:
#>   Units (N)           : 120
#>   Time periods (T)    : 6
#>   Treated cohorts (G) : 3
#>   Covariates (d)      : 2
#>   Features (p)        : 62
#>   Selected size       : 44
#>   Lambda*             : 0.0080
```

Let’s compare
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
against both the truth and
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md):

``` r

cat("True ATT:        ", true_tes$att_true, "\n")
#> True ATT:         3.877778
cat("etwfe() ATT:     ", res_etwfe$att_hat, "\n")
#> etwfe() ATT:      3.88994
cat("betwfe() ATT:    ", res_betwfe$att_hat, "\n")
#> betwfe() ATT:     3.796829
cat("etwfe sq. error: ", (res_etwfe$att_hat - true_tes$att_true)^2, "\n")
#> etwfe sq. error:  0.0001479292
cat("betwfe sq. error:", (res_betwfe$att_hat - true_tes$att_true)^2, "\n")
#> betwfe sq. error: 0.006552738
```

Here the bridge penalty shrinks the estimate toward zero relative to
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
adding noticeable bias—a textbook example of the bias-variance
trade-off. In sparser or noisier settings, the variance reduction can
outweigh that shrinkage bias and let
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
beat
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md).

## Fitting without covariates

The examples above include `d = 2` time-invariant covariates. Every
estimator in [fetwfe](https://gregfaletto.github.io/fetwfePackage/) also
works without covariates if you pass `covs = c()` (or `NULL`), or if you
simulate with `genCoefs(d = 0, ...)`. Let’s run the same simulation
setup with `d = 0` so you can see how
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
and
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
behave in that simpler setting:

``` r

sim_coefs_d0 <- genCoefs(
  G         = 3,
  T         = 6,
  d         = 0,
  density   = 0.5,
  eff_size  = 2,
  seed      = 20260510
)

sim_data_d0 <- simulateData(
  sim_coefs_d0,
  N            = 120,
  sig_eps_sq   = 1,
  sig_eps_c_sq = 1,
  seed         = 20260510
)

true_tes_d0 <- getTes(sim_coefs_d0)
cat("True overall ATT (no covariates):", true_tes_d0$att_true, "\n")
#> True overall ATT (no covariates): 2.866667
```

First,
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
without covariates:

``` r

res_etwfe_d0 <- etwfeWithSimulatedData(sim_data_d0)
summary(res_etwfe_d0)
#> Summary of Extended Two-Way Fixed Effects
#> ========================================
#> 
#> Overall ATT: 2.8106  (SE = 0.2865, p = 1.005e-22, 95% CI = [2.2491, 3.3720])
#> 
#> CATT (preview) [simultaneous 95% CI]:
#>  cohort estimate        se    ci_low  ci_high       p_value
#>       2 1.655517 0.2397239 1.0861471 2.224886  1.340283e-11
#>       3 0.986391 0.2045793 0.5004936 1.472288  4.175660e-06
#>       4 6.007912 0.2204793 5.4842508 6.531574 1.692525e-163
#> 
#> Event Study (preview) [simultaneous 95% CI]:
#>  event_time n_cohorts   estimate        se     ci_low   ci_high      p_value
#>           0         3  2.6770252 0.1887347  2.2041868 3.1498635 1.149940e-45
#>           1         3  3.9034009 0.2558687  3.2623713 4.5444304 1.513714e-52
#>           2         3  3.2967194 0.4251658  2.2315487 4.3618900 2.464695e-14
#>           3         2 -0.1374173 0.2425199 -0.7450040 0.4701694 9.671468e-01
#>           4         1 -0.1239275 0.3358938 -0.9654445 0.7175895 9.948357e-01
#> 
#> Model Details:
#>   Units (N)           : 120
#>   Time periods (T)    : 6
#>   Treated cohorts (G) : 3
#>   Covariates (d)      : 0
#>   Features (p)        : 20
```

Next,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
without covariates:

``` r

res_fetwfe_d0 <- fetwfeWithSimulatedData(sim_data_d0)
summary(res_fetwfe_d0)
#> Summary of Fused Extended Two-Way Fixed Effects
#> ================================================
#> 
#> Overall ATT: 2.7531  (SE = 0.2601, p = 3.447e-26, 95% CI = [2.2434, 3.2628])
#> Selected: TRUE
#> 
#> CATT (preview) [simultaneous 95% CI]:
#>  cohort estimate        se    ci_low  ci_high       p_value selected
#>       2 1.548112 0.1638030 1.1597730 1.936450  3.354184e-21     TRUE
#>       3 0.988813 0.1342280 0.6705898 1.307036  3.824718e-13     TRUE
#>       4 5.921231 0.1779633 5.4993218 6.343141 9.747206e-243     TRUE
#> 
#> Event Study (preview) [simultaneous 95% CI]:
#>  event_time n_cohorts    estimate        se     ci_low   ci_high      p_value
#>           0         3  2.63084186 0.1606606  2.2309078 3.0307759 2.877789e-60
#>           1         3  3.76084837 0.2143360  3.2272995 4.2943972 6.325140e-69
#>           2         3  3.18888203 0.4106127  2.1667395 4.2110246 2.042810e-14
#>           3         2 -0.08321408 0.1444795 -0.4428683 0.2764402 9.583021e-01
#>           4         1 -0.02332782 0.2025556 -0.5275515 0.4808958 9.999752e-01
#> 
#> Model Details:
#>   Units (N)           : 120
#>   Time periods (T)    : 6
#>   Treated cohorts (G) : 3
#>   Covariates (d)      : 0
#>   Features (p)        : 20
#>   Selected size       : 12
#>   Lambda*             : 0.0078
```

Let’s compare both overall ATT estimates to the truth:

``` r

cat("True ATT:        ", true_tes_d0$att_true, "\n")
#> True ATT:         2.866667
cat("etwfe() ATT:     ", res_etwfe_d0$att_hat, "\n")
#> etwfe() ATT:      2.810574
cat("fetwfe() ATT:    ", res_fetwfe_d0$att_hat, "\n")
#> fetwfe() ATT:     2.753112
cat("etwfe sq. error: ", (res_etwfe_d0$att_hat - true_tes_d0$att_true)^2, "\n")
#> etwfe sq. error:  0.003146414
cat("fetwfe sq. error:", (res_fetwfe_d0$att_hat - true_tes_d0$att_true)^2, "\n")
#> fetwfe sq. error: 0.0128947
```

Two practical differences are worth pointing out here:

- **Smaller design matrix.** Dropping covariates removes all covariate
  main effects and covariate interactions from the regression. Both
  estimators run faster, and under `add_ridge = FALSE`,
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  only needs at least one unit per cohort instead of `d + 1`.
- **Why overall `att_se` changes here vs. in real data.** Both simulated
  demos pass the same known noise variances, `sig_eps_sq = 1` and
  `sig_eps_c_sq = 1`, and the cohort-specific CATT standard errors are
  nearly identical. The overall `att_se` is larger in the `d = 0` demo
  only because this
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  draw has wider dispersion across the cohort ATTs, which increases the
  cohort-weight (propensity-score) variance term `att_var_2`. In real
  observational data, dropping predictive covariates is a different
  story. It can inflate the estimated residual variance and put
  conditional parallel trends at risk.

You don’t need any special preprocessing when `covs = c()` (or `NULL`).
The data-prep pipeline skips the covariate-interaction columns
automatically across
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
and
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md).

## Visualizing event-time effects

All three estimators support
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) along with
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
which returns a tidy data frame of treatment-effect estimates pooled by
event time. The plot shows event time `e = t - g` (periods since a
cohort’s first treated period) on the x-axis and the cohort-weighted
average treatment effect at each event time on the y-axis, complete with
confidence intervals. Event-time weights are proportional to cohort
sizes (see
[`?eventStudy`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)),
and the variance combines a regression coefficient term and a cohort
probability term just like the overall ATT standard error.

Here are the event-time estimates and plot for
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md):

``` r

eventStudy(res_etwfe)
#>   event_time n_cohorts estimate        se   ci_low  ci_high      p_value
#> 1          0         3 3.368180 0.1994002 2.865330 3.871030 5.191193e-64
#> 2          1         3 3.855024 0.1926492 3.369199 4.340850 4.453268e-89
#> 3          2         3 3.447353 0.2684186 2.770452 4.124255 9.391175e-38
#> 4          3         2 5.046964 0.2749486 4.353595 5.740333 2.954337e-75
#> 5          4         1 5.864494 0.3432443 4.998895 6.730092 1.903702e-65
```

``` r

plot(res_etwfe)
```

![](etwfe_betwfe_vignette_files/figure-html/unnamed-chunk-12-1.png)

And here are the corresponding event-time estimates and plot for
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
on the same panel:

``` r

eventStudy(res_betwfe)
#>   event_time n_cohorts estimate        se   ci_low  ci_high       p_value
#> 1          0         3 3.276101 0.1871952 2.798837 3.753366  1.407975e-68
#> 2          1         3 3.727405 0.1723928 3.287880 4.166929 1.125703e-103
#> 3          2         3 3.350116 0.2311112 2.760886 3.939347  1.290050e-47
#> 4          3         2 4.940002 0.2165696 4.387846 5.492157 3.629359e-115
#> 5          4         1 5.778623 0.2320470 5.187007 6.370239 6.935036e-137
```

``` r

plot(res_betwfe)
```

![](etwfe_betwfe_vignette_files/figure-html/unnamed-chunk-14-1.png)

[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
gives you the underlying data frame, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot2` object you can customize further. Because `ggplot2` is in
`Suggests:`, you need it installed for
[`plot()`](https://rdrr.io/r/graphics/plot.default.html), while the
estimators work without it.

There’s also a parallel
[`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
accessor that returns per-cohort ATT estimates as a tidy data frame (the
same information stored in `res$catt_df`):

``` r

cohortStudy(res_etwfe)
#>   cohort estimate        se   ci_low  ci_high      p_value
#> 1      2 4.658986 0.2422635 4.083908 5.234063 2.034096e-82
#> 2      3 3.773047 0.2080983 3.279070 4.267023 1.811603e-73
#> 3      4 3.104032 0.2240861 2.572104 3.635960 1.237808e-43
```

Both
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
and
[`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
have [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html)
methods. See
[`vignette("fetwfe", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/fetwfe.md)
for examples of the `broom` workflow.

## When to use which

If you aren’t sure which estimator to fit on a given panel, here’s a
simple rule of thumb:

- **Use
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  by default** for applied work, especially when you have many cohorts,
  many time periods, or covariates where pooling across cells reduces
  variance.
- **Use
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  as an ablation** when you want to see how much the fusion
  transformation adds on top of plain bridge shrinkage. Comparing
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  and
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  on the same panel isolates the effect of fusion.
- **Use
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  as an unpenalized benchmark** when your cohorts are large enough
  relative to `d` that OLS is well-conditioned and you want to check how
  much shrinkage
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  is applying.

## References

- Faletto, G. (2025). Fused Extended Two-Way Fixed Effects for
  Difference-in-Differences with Staggered Adoptions. [arXiv preprint
  arXiv:2312.05985](https://arxiv.org/abs/2312.05985).
- Wooldridge, J. M. (2021). Two-Way Fixed Effects, the Two-Way Mundlak
  Regression, and Difference-in-Differences Estimators. *SSRN Working
  Paper No. 3906345*.
