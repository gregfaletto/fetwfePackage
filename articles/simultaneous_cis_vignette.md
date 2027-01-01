# Simultaneous confidence bands and the zero-effect test

``` r

library(fetwfe)
```

This vignette covers the **family-wise inference** tools in `fetwfe`:
joint confidence bands via
[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
(for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
and
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md))
and the implicit zero-effect test built into the `selected` flag for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md).

For how standard errors are computed, see the companion vignette
[`vignette("inference_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md).
We’ll reuse that vignette’s small simulated panel here:

``` r

set.seed(2026)
sim_coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
sim_data <- simulateData(
  sim_coefs,
  N = 120,
  sig_eps_sq = 1,
  sig_eps_c_sq = 0.5,
  seed = NA
)

res_default <- fetwfe(
  pdata = sim_data$pdata,
  time_var = sim_data$time_var,
  unit_var = sim_data$unit_var,
  treatment = sim_data$treatment,
  covs = sim_data$covs,
  response = sim_data$response,
  sig_eps_sq = sim_data$sig_eps_sq,
  sig_eps_c_sq = sim_data$sig_eps_c_sq
)
```

## Simultaneous confidence intervals with `simultaneousCIs()`

Pointwise standard errors and Wald intervals give `1 - alpha` coverage
one effect at a time. For any single cohort ATT or event-time
coefficient, the CI covers the true effect with probability close to
`1 - alpha`. But if you make a joint claim across multiple effects (like
“no event-time coefficient is significantly positive at the 5% level”),
pointwise coverage isn’t enough. When you look at a family of `K`
effects at once, the chance that every coefficient falls inside its
pointwise CI can drop well below `1 - alpha`.

[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
builds intervals with family-wise coverage at the requested `1 - alpha`.
It uses the exact joint multivariate-normal critical value
$`c_{1-\alpha}`$, defined as the $`(1 - \alpha)`$ quantile of
$`\max_k |Z_k|`$ where $`Z \sim N(0, \rho)`$ and $`\rho`$ is the
correlation matrix of the family’s joint covariance. In fixed
dimensions, this joint Gaussianity holds asymptotically (for
fixed-weight and two-sample cohort-weight linear combinations, scalar
results are Theorems 6.4(a)–(b) and D.2(b) of Faletto 2025; joint
normality follows by the Cramér–Wold device), with no high-dimensional
correction needed.

Here’s an event-study band on `res_default`:

``` r

sci <- simultaneousCIs(res_default, family = "event_study", alpha = 0.05)
print(sci)
#> Parametric simultaneous (1 - alpha) confidence intervals
#> Family: event_study, K = 5, alpha = 0.05
#> Simultaneous critical value: 2.4875 (pointwise 1.9600, Bonferroni 2.5758)
#> 
#>  effect   estimate simultaneous_ci_low simultaneous_ci_high pointwise_ci_low
#>      e0  0.5305840          -0.1830623            1.2442303      -0.03172525
#>      e1 -0.5988872          -1.6346010            0.4368266      -1.41496575
#>      e2 -0.3743393          -1.5114124            0.7627338      -1.27028272
#>      e3 -3.6261058          -5.1624157           -2.0897959      -4.83662322
#>      e4  0.4891180          -0.5459237            1.5241597      -0.32643096
#>  pointwise_ci_high
#>          1.0928933
#>          0.2171914
#>          0.5216041
#>         -2.4155884
#>          1.3046670
```

The returned `simultaneous_cis` S3 object has four main slots:

- `$ci`: the data frame of estimates, simultaneous bounds, and pointwise
  bounds.
- `$critical_value`: the simultaneous critical value $`c_{1-\alpha}`$.
- `$pointwise_critical_value`: the pointwise $`z_{1-\alpha/2}`$, for
  comparison.
- `$bonferroni_critical_value`: the Bonferroni upper bound
  $`z_{1-\alpha/(2K)}`$.

In DiD applications, event-study estimates are usually positively
correlated because they share the regression coefficient variance piece.
So the analytic simultaneous critical value lies between the pointwise
and Bonferroni values, giving narrower intervals than Bonferroni while
maintaining family-wise coverage.

You can pick from four effect families:

- `"event_study"`: one effect per post-treatment event time.
- `"cohort"`: one effect per treated cohort.
- `"all_post_treatment"`: one effect per `(g, t)` cell.
- `"custom"`: a user-supplied `K x num_treats` contrast matrix following
  the `multcomp::glht()` convention (see
  [`?simultaneousCIs`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)).

One caveat for
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md):
because it estimates a single pooled effect per cohort, it supports only
`"cohort"` and `"custom"`. Asking for `"event_study"` or
`"all_post_treatment"` on a
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
fit throws an error.

Under the hood,
[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
computes the critical value with
[`mvtnorm::qmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/qmvnorm.html)
using
[`mvtnorm::GenzBretz()`](https://rdrr.io/pkg/mvtnorm/man/algorithms.html),
scaling its integration budget and error tolerance to the family size
and `alpha`. If a checked integration stops short of tolerance, the
function retries once below the budget cap and signals a classed
`"fetwfe_mvtnorm_tolerance"` warning if it still misses. The returned
value is then clipped to its exact theoretical bounds (see “Numerical
integration” in
[`?simultaneousCIs`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)).
For large families or very small `alpha`, `method = "bootstrap"` avoids
multivariate-normal integration altogether.

Calls to
[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
are deterministic. Passing the same fit, family, `alpha`, and
`contrasts` always produces the same critical value and adjusted
p-values. The function achieves this by saving and restoring your
`.Random.seed` while using a fixed internal seed for each integration.
Your RNG state isn’t mutated.

Because simultaneous bands are computed by default at fit time,
`mvtnorm` is an `Imports` dependency and installs automatically with
`fetwfe`. The `plot.simultaneous_cis` method also needs `ggplot2`, which
is in `Suggests`. Install it with `install.packages("ggplot2")` if you
haven’t already.

The default analytic path targets the same simultaneous band as
`did::aggte(cband = TRUE)` from the `did` package (Callaway and
Sant’Anna, 2021), which uses the multiplier bootstrap of Chernozhukov,
Chetverikov, and Kato (2013). Asymptotically, the two critical values
match under fixed-dimensional Gaussianity. The difference is that
[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)’s
analytic path is deterministic, whereas a multiplier bootstrap is
stochastic.

### The multiplier bootstrap (`method = "bootstrap"`)

Setting `method = "bootstrap"` computes a multiplier-bootstrap sup-t
critical value following Chernozhukov, Chetverikov, and Kato (2013)—the
same procedure `did` uses. It perturbs the centered per-unit influence
functions $`\hat f_i^{(k)} - \bar{\hat f}^{(k)}`$ with random
multipliers $`\xi_i`$ (`multiplier = "rademacher"`, `"mammen"`, or
`"webb"`), forms
$`T^{(b)} = \max_k |\frac{1}{N}\sum_i \xi_i (\hat f_i^{(k)} - \bar{\hat f}^{(k)})| / \widehat{\mathrm{sd}}_k`$
across $`B`$ replicates, and takes the $`(1-\alpha)`$ quantile.

As both $`N`$ and $`B`$ grow, the analytic and bootstrap critical values
agree under fixed-dimensional Gaussianity. In finite samples, though,
they can differ even when $`B`$ is large. Three things explain the gap.
Discrete multipliers over empirical per-unit influence functions have
non-Gaussian finite-sample tails (for example, bounded Rademacher
weights have lighter tails than a Gaussian, which can pull the quantile
slightly below `qmvnorm` at modest sample sizes). On a non-`cluster` fit
like `res_default`, the analytic path uses model-based correlation while
the bootstrap uses cluster-robust correlation. And finite $`B`$ adds
Monte Carlo noise.

``` r

sci_boot <- simultaneousCIs(res_default, family = "all_post_treatment",
                            method = "bootstrap", B = 1000, seed = 1)
c(pointwise  = sci_boot$pointwise_critical_value,
  analytic   = simultaneousCIs(res_default, family = "all_post_treatment")$critical_value,
  bootstrap  = sci_boot$critical_value,
  bonferroni = sci_boot$bonferroni_critical_value)
#>  pointwise   analytic  bootstrap bonferroni 
#>   1.959964   2.609750   2.481746   2.865260
```

There are two main reasons to use the bootstrap:

- **It scales to large families.** `qmvnorm` slows down and loses
  accuracy once you have hundreds of effects, such as the full cohort
  $`\times`$ event-time grid. The bootstrap scales linearly in
  $`B \cdot K`$.
- **It is heteroskedasticity- and cluster-robust by construction.** Its
  per-unit influence matrix $`F`$ for the regression noise reproduces
  the cluster-robust joint covariance ($`\mathrm{crossprod}(F)/(NT)^2`$
  matches it up to the $`N/(N-1)`$ small-sample factor). On a
  `se_type = "cluster"` fit, the bootstrap per-effect standard errors
  match the analytic ones exactly, and on a default fit the bootstrap
  still gives the cluster-robust band.

Pass an integer `seed` if you want reproducible draws. With
`seed = NULL`, the bootstrap draws from your ambient RNG.

`method = "bootstrap"` supports every family available for the fitted
object (all four for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
and
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
and `"cohort"` and `"custom"` for
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)).
Alongside the regression stream, the bootstrap draws a second,
independent multiplier stream. It perturbs the per-unit influence
functions of the estimated cohort weights (for `family = "event_study"`)
and of the estimated covariate means of the cohorts (for fits with
covariates). This reproduces the analytic variance decomposition
$`\Sigma = \Sigma_1 + \Sigma_2 + \Sigma_3`$.

Event-study estimates are the family with a nonzero propensity term
$`\Sigma_2`$, because each event-time effect pools across cohorts
treated by that event time using estimated cohort weights. Without
`indep_counts`, those weights are the sample proportions
$`\hat\pi_g = N_g / N`$, whose per-unit influence function is
$`\xi_i = e_{W_i} - \hat\pi`$.

The term $`\Sigma_3`$ comes from centering the covariates at each
cohort’s sample means. It’s zero without covariates, and
[`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md)
explains it. Neither the cohort shares nor the covariate means depend on
outcome noise, and the errors in a cohort’s covariate means average to
zero whatever the shares are. So the three errors are asymptotically
uncorrelated (shown in a revision of Faletto (2025) in preparation; see
[`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md)).
Their variances add with no cross-term, and that’s why the multipliers
are drawn independently.

On a `se_type = "cluster"` fit, the event-study bootstrap per-effect
standard errors match the analytic ones to machine precision. The
analytic and bootstrap critical values still agree asymptotically and
differ slightly in finite samples for the reasons above, plus an
$`O(1/N)`$`cadjust` weighting difference between $`\Sigma_1`$ and the
other terms. The chunk below runs on the non-`cluster` fit
`res_default`:

``` r

es_boot <- simultaneousCIs(res_default, family = "event_study",
                           method = "bootstrap", B = 1000, seed = 1)
c(pointwise  = es_boot$pointwise_critical_value,
  analytic   = simultaneousCIs(res_default, family = "event_study")$critical_value,
  bootstrap  = es_boot$critical_value,
  bonferroni = es_boot$bonferroni_critical_value)
#>  pointwise   analytic  bootstrap bonferroni 
#>   1.959964   2.487459   2.342977   2.575829
```

### High-dimensional panels ($`p \geq NT`$)

When the full design has $`p \geq NT`$, the analytic Gram matrix isn’t
invertible and there’s no analytic sup-t band. For a
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
fit, `method = "bootstrap"` switches automatically to the full-design
**desparsified** construction from the high-dimensional FETWFE theory.
Each effect’s debiasing direction comes from a nodewise relaxed inverse
of the singular Gram matrix via `riesz_lasso`, combined with residuals
from a separate cross-validated `q = 1` fused-lasso nuisance fit on the
same design instead of the fit’s own bridge estimate.

This desparsified band is uniformly valid (not a post-selection band;
shown in a revision of Faletto (2025) in preparation; see
[`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md)),
and it’s the only route to simultaneous bands when $`p \geq NT`$. It
works for `family = "event_study"` too, adding the per-unit propensity
channel for $`\Sigma_2`$. In the high-dimensional regime, the band is
**centered on the debiased estimate** instead of the post-selection
bridge estimate, which would otherwise introduce selection bias. You can
generate $`p > NT`$ panels to experiment with using
[`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
(see
[`?simulateData`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)).

The high-dimensional construction is backed by simulation validation for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
fits: both the scalar overall-ATT interval (coverage 0.941) and the
family-wise event-study band (coverage 0.920) achieve near-nominal
coverage at the studied $`p > NT`$ design (shown in a revision of
Faletto (2025) in preparation; see
[`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md)).
In that design, the treatment effects don’t vary with the covariates. If
yours do, the lasso shrinks the estimated interactions toward zero, so
$`\Sigma_3`$ comes out too small and the intervals can be too narrow.
Both of those runs used `lambda_c = "cv"`, while the package default
uses the fixed theory scale `lambda_c = 1.0`.

You can tune the nodewise penalty
`lambda_node = lambda_c * max(|a|) * sqrt(log(p) / N)` through
`lambda_c`. If `lambda_c` is too small, the debiasing directions can
become infeasible and trigger a warning. You can pass either a positive
constant (default `1.0`) or `lambda_c = "cv"`, which picks one constant
per fit by cross-validating the Riesz loss over the KKT-feasible region
(defaulting to `1.0` if no grid value is feasible). In the
high-dimensional regime, the returned object includes diagnostic fields
for `regime`, `lambda_c`, `lambda_c_selection`, `lambda_cv` (when
`lambda_c = "cv"`), per-effect `feasibility`, `converged`, and
`lambda_node`, plus `propensity_feasibility`, `propensity_converged`,
and `propensity_lambda_node` on `family = "event_study"`.

Notice how narrow the valid high-dimensional path is. It applies
**only** to
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
with `method = "bootstrap"`. Every other $`p \geq NT`$ combination uses
the fixed-$`p`$ selected-support band instead and emits a classed
`"fetwfe_highdim_postselection_band"` warning. That includes any
non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
estimator (such as
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md))
under either method, where no valid high-dimensional band exists, as
well as
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
under the default `method = "analytic"`, where switching to
`method = "bootstrap"` fixes the problem. In simulation, that
post-selection band substantially under-covers when $`p \geq NT`$ (even
when the selected support is low-dimensional), because bridge shrinkage
biases the band center toward zero and post-selection SEs understate
sampling variability.
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
emits the same warning for the same reason. You can catch or muffle
`"fetwfe_highdim_postselection_band"` with
[`withCallingHandlers()`](https://rdrr.io/r/base/conditions.html). At
fit time, `ci_type = "simultaneous"` doesn’t emit that warning. Instead,
on $`p \geq NT`$ fits with computed standard errors (including
`ci_type = "pointwise"` fits),
[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) add a two-line
post-selection caveat under the CATT preview and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) displays the
same two-line caveat as its caption when intervals are drawn (see
[`?plot.fetwfe`](https://gregfaletto.github.io/fetwfePackage/reference/plot.fetwfe.md)),
naming whether the simultaneous fallback band or pointwise
post-selection intervals are shown.

Two $`p \geq NT`$ edge cases behave differently from that warning:

- **All-zero bridge support.** If the bridge penalty zeros out every
  treatment effect, the analytic path and
  non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  estimators return a degenerate all-zero band with a separate
  `"bridge selection is NOT consistent"` warning. A high-dimensional
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit with `method = "bootstrap"` still computes the nonzero
  desparsified band, because the desparsified construction doesn’t
  depend on the bridge support.
- **`gls = FALSE`
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  only).** A `gls = FALSE` (`calc_ses = FALSE`) fit has no analytic
  standard errors. Calling `method = "analytic"` throws an error instead
  of warning. At $`p \geq NT`$, `method = "bootstrap"` still works
  because the desparsified band is built from the empirical per-unit
  influence function. At $`p < NT`$, though, `gls = FALSE` also errors
  under `method = "bootstrap"`.

### Simultaneous bands are the default: the `ci_type` argument

By default,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
and
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
return simultaneous confidence bounds, matching `did`’s `cband = TRUE`
default. The fit-time argument
`ci_type = c("simultaneous", "pointwise")` controls which bounds are
computed:

- `ci_type = "simultaneous"` (the default) sets `catt_df$ci_low` and
  `catt_df$ci_high` to the simultaneous bounds over the cohort family,
  and sets
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)’s
  `ci_low` and `ci_high` to the simultaneous bounds over the event-study
  family. These are the same bounds returned by
  `simultaneousCIs(fit, family = "cohort")` and
  `simultaneousCIs(fit, family = "event_study")`.
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) label them
  `[simultaneous 95% CI]`,
  [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html)
  passes them straight through on the fit,
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  and
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md),
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  simultaneous error bars under its standard title.
- `ci_type = "pointwise"` returns standard pointwise Wald intervals
  (`estimate ± qnorm(1 - alpha/2) * se`) everywhere.

Both the interval bounds and the per-cohort `p_value` column follow
`ci_type`. Under `"simultaneous"`, `p_value` is the single-step
multiplicity-adjusted p-value matching the band, which is the dual of
the simultaneous CI up to numerical integration error (see
[`?simultaneousCIs`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)).
Under `"pointwise"`, it’s the ordinary Wald p-value. The standard errors
(`se`) and selection flags (`selected`, on
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
fits) don’t depend on `ci_type`. Neither do the overall ATT interval and
p-value, because the overall ATT is a single scalar (`K = 1`) with no
multiplicity adjustment. For the bounds, the only change is swapping
`qnorm(1 - alpha/2)` for the joint critical value $`c_{1-\alpha}`$.

``` r

fit_sim <- fetwfeWithSimulatedData(sim_data) # ci_type = "simultaneous" (default)
fit_pw <- fetwfeWithSimulatedData(sim_data, ci_type = "pointwise")

# Same point estimates and SEs; only the bounds differ (simultaneous wider).
cbind(
  estimate = fit_sim$catt_df$estimate,
  se = fit_sim$catt_df$se,
  simul_width = fit_sim$catt_df$ci_high - fit_sim$catt_df$ci_low,
  pointwise_width = fit_pw$catt_df$ci_high - fit_pw$catt_df$ci_low
)
#>        estimate        se simul_width pointwise_width
#> [1,] -0.2932887 0.1043793   0.4984099       0.4091592
#> [2,] -2.3716746 0.5865013   2.8005374       2.2990428
#> [3,]  1.8250140 0.8023860   3.8313849       3.1452955
```

Because the tidiers pass the fitted object’s bounds through untouched,
`broom::tidy(fit)`’s cohort rows, `summary(fit)`, `cohortStudy(fit)`,
and `plot(fit, type = "catt")` all report the same simultaneous bounds
at the fit’s `alpha` (while the overall ATT row of `broom::tidy(fit)` is
still the scalar pointwise interval). Watch for one subtlety if you
override `alpha` inside
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). On the default
`type = "event_study"` view,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) forwards
`alpha` to
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
and still draws simultaneous bars at the new `alpha`, whereas on
`type = "catt"`, overriding `alpha` recomputes pointwise bounds instead.
When standard errors are unavailable, the bounds are `NA` under both
`ci_type` settings and the fit still succeeds without error.

## Selection consistency as an implicit zero-effect test

In applied work, you often want to know whether a cohort’s treatment
effect is distinguishable from zero—and whether you can actually
conclude that it is zero. For
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
the estimator gives you an answer directly when it zeros a cohort out
([`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
and
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
don’t return a `selected` column). Because the bridge penalty has
**restriction selection consistency** (Theorem 6.2 of Faletto 2025),
`selected = FALSE` on `catt_df` provides a selection-based conclusion of
$`H_0: \tau_{\text{ATT}}(g) = 0`$ with no extra computation:

- `selected = TRUE` (estimate $`\neq 0`$) means the estimator kept the
  cohort. Caution: `selected = TRUE` doesn’t show that the average
  effect is nonzero.
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  often keep a cohort whose average effect is zero, for example if its
  effect varies with the covariates.
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  can also keep it if an earlier cohort has a nonzero effect, because it
  shrinks the differences between the cohorts’ effects, not the effects
  themselves. The interval and p-value are a better guide, but those
  from
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  can also wrongly point to an effect, most of all in small samples: the
  penalty pulls the estimate toward the neighboring cohorts’ effects,
  and the standard error doesn’t count that. As a check, compare with
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  which has no penalty. It needs more units than covariates in every
  cohort and in the never-treated group.
- `selected = FALSE` (estimate equal to $`0`$) is the asymptotic analog
  of **failing to reject $`H_0`$**—and under Theorem 6.2, it supports
  the stronger conclusion that the true effect is zero with probability
  tending to one.

When the penalty zeros out a cohort on a fit with standard errors,
`catt_df` reports `estimate == 0`, `se == 0`, and `p_value == NA` by
construction. There’s no Wald p-value to check, because the `selected`
flag gives the zero-effect conclusion directly. (You can also read a
shorter introduction under “Testing the zero-effect null” in
[`vignette("fetwfe", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/fetwfe.md).)

### Why this is stronger than a confidence interval on an unregularized estimator

For an unregularized estimator like OLS or plain
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
the estimate $`\hat\beta`$ is a continuous random variable. Observing
$`\hat\beta = 0`$ exactly is a measure-zero event—it almost never
happens, and it wouldn’t tell you anything about the truth if it did.
All an unregularized estimator can say is that the confidence interval
contains $`0`$. You fail to reject the null, and you can’t accept it.

Selection consistency changes that. Theorem 6.2 applies to the fused
differences that the bridge penalty acts on: each zero difference is
estimated as $`0`$ exactly with probability tending to $`1`$, and each
nonzero one as nonzero with probability tending to $`1`$. That carries
over to an effect $`\tau_{\text{ATT}}(g,t) = 0`$ whenever all penalized
differences that add up to it are zero, giving
$`\lim_{N\to\infty} P(\hat\tau_{\text{ATT}}(g,t) = 0) = 1`$, which
Faletto (2025) calls “stronger than convergence in probability to
$`0`$.”

It helps to be clear about which part of the theory does which job. When
the penalty sets an effect to $`0`$, a conventional Wald statistic
**can’t** test the zero null because the estimate isn’t asymptotically
normal (it converges in probability to $`0`$ even after scaling by
$`\sqrt{N}`$); there’s no valid Wald test there, and you use selection
consistency and `selected = FALSE` instead. When the estimator keeps an
effect (`selected = TRUE`), use the confidence interval or p-value,
keeping the finite-sample shrinkage caution above in mind. On the
selected support, FETWFE is $`\sqrt{N}`$-consistent and asymptotically
Gaussian (the oracle property of Theorem 6.3), giving the Wald
confidence intervals and p-values of Theorem 6.4 documented in
[`vignette("inference_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md).
So on a fit with standard errors, `selected = TRUE` cohorts get the
usual CIs and finite p-values, while `selected = FALSE` cohorts carry
the stronger selection-based zero-effect conclusion.

### The `q < 1` caveat

This implicit test depends on selection consistency, which Faletto
(2025) proves **only for the bridge exponent $`q \in (0, 1)`$**. The
package default $`q = 0.5`$ satisfies that condition. For $`q = 1`$ (the
lasso), selection consistency of FETWFE isn’t proven, and the implicit
test framing doesn’t apply. Read `selected = FALSE` as evidence of a
zero effect only when $`q < 1`$.

### A worked example with known truth

The easiest way to see the implicit test in action is on simulated data
where we know the truth. We’ll draw coefficients so that the middle
treated cohort has a true average treatment effect of zero—and no
treatment-covariate interactions, so its effect does not vary with the
covariates—while its two neighbors are nonzero, then check whether
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
zeros out that exact cohort.
[`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
returns the true per-cohort effects for comparison.

``` r

# Known truth: cohort 3 (the middle treated cohort) has a true effect of
# exactly zero; cohorts 2 and 4 are nonzero.
coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.2, eff_size = 2, seed = 523)
getTes(coefs)$actual_cohort_tes
#> [1] 0.8000000 0.0000000 0.6666667

dat <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 523)
res <- fetwfeWithSimulatedData(dat, verbose = FALSE)

# The implicit test: the `selected` and `p_value` columns of catt_df.
res$catt_df[, c("cohort", "estimate", "se", "p_value", "selected")]
#>   cohort  estimate         se      p_value selected
#> 1      2 0.7896993 0.13692624 1.610710e-08     TRUE
#> 2      3 0.0000000 0.00000000           NA    FALSE
#> 3      4 0.8286004 0.09790884 2.606351e-17     TRUE
```

The true effects are $`(0.8, 0, 0.667)`$, meaning cohort 3’s true effect
is zero.
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
selects out cohort 3 (returning `selected = FALSE`, an estimate of
$`0`$, and `p_value = NA`) and keeps cohorts 2 and 4 with
`selected = TRUE` and finite standard errors and p-values. Under the
convention above, cohort 3 carries the selection-based zero-effect
conclusion while cohorts 2 and 4 are evaluated through their confidence
intervals and p-values, matching the known truth.
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
sets cohort 3 to zero here because cohort 2’s effect is zero in its
first treated period. Cohort 2’s true effects by period are 0, 0, 0, 2,
and 2, or 0.8 on average. If its effect were 0.8 in every period,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
would keep cohort 3 in this example, though with a p-value far above
0.05.

### Scope: the post-treatment zero-effect test

Right now, `fetwfe` estimates only post-treatment effects (event times
$`e \geq 0`$). So this example is specifically a **post-treatment**
zero-effect test surfaced through `catt_df`. The same selection
consistency logic would extend to two further tests if the corresponding
specifications were added later: selecting out pre-treatment placebo
coefficients would give a **parallel trends test**, and selecting out
parameters for heterogeneous trends would give a **homogeneous trends
test**. The package doesn’t estimate those terms today, and this
vignette makes no claim to run either test. They’re noted only as
natural extensions of the same `selected` reasoning.

## References

Callaway, B., and Sant’Anna, P. H. C. (2021). “Difference-in-Differences
with Multiple Time Periods.” *Journal of Econometrics* 225(2), 200–230.

Chernozhukov, V., Chetverikov, D., and Kato, K. (2013). “Gaussian
Approximations and Multiplier Bootstrap for Maxima of Sums of
High-Dimensional Random Vectors.” *The Annals of Statistics* 41(6),
2786–2819.

Faletto, G. (2025). “Fused Extended Two-Way Fixed Effects for
Difference-in-Differences with Staggered Adoptions.” *arXiv preprint*
[arXiv:2312.05985](https://arxiv.org/abs/2312.05985).
