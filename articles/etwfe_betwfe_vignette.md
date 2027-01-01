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
#> Overall ATT: 3.9115  (SE = 0.2638, p = 9.578e-50, 95% CI = [3.3945, 4.4285])
#> 
#> CATT (preview) [simultaneous 95% CI]:
#>  cohort estimate        se   ci_low  ci_high      p_value
#>       2 4.528005 0.3515410 3.689180 5.366830 5.799863e-38
#>       3 3.806603 0.3292735 3.020912 4.592295 6.524326e-31
#>       4 3.293563 0.5480081 1.985941 4.601185 5.558221e-09
#> 
#> Event Study (preview) [simultaneous 95% CI]:
#>  event_time n_cohorts estimate        se   ci_low  ci_high      p_value
#>           0         3 3.498276 0.2805113 2.789472 4.207080 1.073729e-35
#>           1         3 4.085389 0.3061273 3.311858 4.858920 1.260058e-40
#>           2         3 3.450104 0.3757892 2.500550 4.399659 4.272769e-20
#>           3         2 4.782416 0.4172837 3.728012 5.836820 2.075287e-30
#>           4         1 5.316447 0.5145688 4.016220 6.616674 5.057685e-25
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
#> Estimated ATT: 3.911521
cat("Squared error:", (res_etwfe$att_hat - true_tes$att_true)^2, "\n")
#> Squared error: 0.001138611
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
#> Overall ATT: 3.8183  (SE = 0.2303, p = 9.259e-62, 95% CI = [3.3671, 4.2696])
#> Selected: TRUE
#> 
#> CATT (preview) [simultaneous 95% CI]:
#>  cohort estimate        se   ci_low  ci_high      p_value selected
#>       2 4.364723 0.3717603 3.477214 5.252233 7.883791e-32     TRUE
#>       3 3.728641 0.2505269 3.130554 4.326728 4.237525e-50     TRUE
#>       4 3.267140 0.4888127 2.100188 4.434091 6.982814e-11     TRUE
#> 
#> Event Study (preview) [simultaneous 95% CI]:
#>  event_time n_cohorts estimate        se   ci_low  ci_high      p_value
#>           0         3 3.409010 0.2566239 2.758985 4.059035 2.863796e-40
#>           1         3 3.958301 0.2663557 3.283625 4.632977 5.907137e-50
#>           2         3 3.351891 0.3648655 2.427691 4.276091 4.052666e-20
#>           3         2 4.673167 0.3763426 3.719896 5.626438 2.104920e-35
#>           4         1 5.223855 0.4875129 3.988991 6.458719 8.626212e-27
#> 
#> Model Details:
#>   Units (N)           : 120
#>   Time periods (T)    : 6
#>   Treated cohorts (G) : 3
#>   Covariates (d)      : 2
#>   Features (p)        : 62
#>   Selected size       : 44
#>   Lambda*             : 0.0072
```

Let’s compare
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
against both the truth and
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md):

``` r

cat("True ATT:        ", true_tes$att_true, "\n")
#> True ATT:         3.877778
cat("etwfe() ATT:     ", res_etwfe$att_hat, "\n")
#> etwfe() ATT:      3.911521
cat("betwfe() ATT:    ", res_betwfe$att_hat, "\n")
#> betwfe() ATT:     3.818347
cat("etwfe sq. error: ", (res_etwfe$att_hat - true_tes$att_true)^2, "\n")
#> etwfe sq. error:  0.001138611
cat("betwfe sq. error:", (res_betwfe$att_hat - true_tes$att_true)^2, "\n")
#> betwfe sq. error: 0.003532067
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
#> Overall ATT: 2.7475  (SE = 0.2597, p = 3.645e-26, 95% CI = [2.2386, 3.2564])
#> Selected: TRUE
#> 
#> CATT (preview) [simultaneous 95% CI]:
#>  cohort  estimate        se   ci_low  ci_high       p_value selected
#>       2 1.5377877 0.1638030 1.149449 1.926126  6.113115e-21     TRUE
#>       3 0.9909943 0.1342280 0.672771 1.309217  3.381739e-13     TRUE
#>       4 5.9102995 0.1779633 5.488390 6.332209 7.524457e-242     TRUE
#> 
#> Event Study (preview) [simultaneous 95% CI]:
#>  event_time n_cohorts    estimate        se     ci_low   ci_high      p_value
#>           0         3  2.62681111 0.1603758  2.2275904 3.0260318 2.697019e-60
#>           1         3  3.74826511 0.2139135  3.2157740 4.2807562 9.675558e-69
#>           2         3  3.18396286 0.4102004  2.1628581 4.2050676 2.142730e-14
#>           3         2 -0.08202224 0.1444565 -0.4416155 0.2775710 9.605300e-01
#>           4         1 -0.02697723 0.2025556 -0.5311954 0.4772409 9.999491e-01
#> 
#> Model Details:
#>   Units (N)           : 120
#>   Time periods (T)    : 6
#>   Treated cohorts (G) : 3
#>   Covariates (d)      : 0
#>   Features (p)        : 20
#>   Selected size       : 12
#>   Lambda*             : 0.0099
```

Let’s compare both overall ATT estimates to the truth:

``` r

cat("True ATT:        ", true_tes_d0$att_true, "\n")
#> True ATT:         2.866667
cat("etwfe() ATT:     ", res_etwfe_d0$att_hat, "\n")
#> etwfe() ATT:      2.810574
cat("fetwfe() ATT:    ", res_fetwfe_d0$att_hat, "\n")
#> fetwfe() ATT:     2.747508
cat("etwfe sq. error: ", (res_etwfe_d0$att_hat - true_tes_d0$att_true)^2, "\n")
#> etwfe sq. error:  0.003146414
cat("fetwfe sq. error:", (res_fetwfe_d0$att_hat - true_tes_d0$att_true)^2, "\n")
#> fetwfe sq. error: 0.01419888
```

Two practical differences are worth pointing out here:

- **Smaller design matrix.** Dropping covariates removes all covariate
  main effects and covariate interactions from the regression. Both
  estimators run faster, and under `add_ridge = FALSE`,
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  only needs at least one unit per cohort instead of `d + 1`.
- **Why the standard errors change here vs. in real data.** Both
  simulated demos pass the same known noise variances, `sig_eps_sq = 1`
  and `sig_eps_c_sq = 1`. The cohort-specific CATT standard errors are
  smaller in the `d = 0` demo, because without covariates there are no
  estimated covariate means to account for (the variance term
  `att_var_3`; see
  [`?etwfe`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)).
  The overall `att_se` is larger in the `d = 0` demo anyway. This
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
and the variance combines the same terms as the overall ATT standard
error: one for the regression coefficients, one for the cohort
probabilities, and one for the estimated covariate means of the cohorts.

Here are the event-time estimates and plot for
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md):

``` r

eventStudy(res_etwfe)
#>   event_time n_cohorts estimate        se   ci_low  ci_high      p_value
#> 1          0         3 3.498276 0.2805113 2.789472 4.207080 1.073729e-35
#> 2          1         3 4.085389 0.3061273 3.311858 4.858920 1.260058e-40
#> 3          2         3 3.450104 0.3757892 2.500550 4.399659 4.272769e-20
#> 4          3         2 4.782416 0.4172837 3.728012 5.836820 2.075287e-30
#> 5          4         1 5.316447 0.5145688 4.016220 6.616674 5.057685e-25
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
#>   event_time n_cohorts estimate        se   ci_low  ci_high      p_value
#> 1          0         3 3.409010 0.2566239 2.758985 4.059035 2.863796e-40
#> 2          1         3 3.958301 0.2663557 3.283625 4.632977 5.907137e-50
#> 3          2         3 3.351891 0.3648655 2.427691 4.276091 4.052666e-20
#> 4          3         2 4.673167 0.3763426 3.719896 5.626438 2.104920e-35
#> 5          4         1 5.223855 0.4875129 3.988991 6.458719 8.626212e-27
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
#> 1      2 4.528005 0.3515410 3.689180 5.366830 5.799863e-38
#> 2      3 3.806603 0.3292735 3.020912 4.592295 6.524326e-31
#> 3      4 3.293563 0.5480081 1.985941 4.601185 5.558221e-09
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
