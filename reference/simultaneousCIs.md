# Parametric simultaneous (1 - alpha) confidence intervals over a family of treatment effects

Computes simultaneous (family-wise) confidence intervals for a
user-specified family of treatment effects from a fitted FETWFE / ETWFE
/ BETWFE / twfeCovs object. The simultaneous critical value
`c_{1 - alpha}` is the `(1 - alpha)` quantile of `max_k |Z_k|` where `Z`
follows a multivariate normal with correlation matrix `cov2cor(Sigma)`;
it is computed deterministically via
[`mvtnorm::qmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/qmvnorm.html). In
fixed dimensions, the family of linear combinations of treatment-effect
estimates is asymptotically multivariate normal with a covariance
estimable from the package's existing variance machinery (for
fixed-weight and two-sample cohort-weight families, scalar results are
Theorems 6.4(a)–(b) and D.2(b) of Faletto 2025; joint normality follows
by the Cramer-Wold device); no high-dimensional correction is needed in
that regime.

The pointwise critical value `qnorm(1 - alpha/2)` (per-effect coverage)
and the Bonferroni-conservative critical value `qnorm(1 - alpha/(2K))`
(family-wise coverage with no correlation assumption) are returned for
side-by-side comparison. Under `method = "analytic"`, the simultaneous
critical value always lies between them (typically smaller than
Bonferroni when `K > 1` and effects are correlated, as in
difference-in-differences, where effects share the
regression-coefficient variance piece). Under `method = "bootstrap"`,
`$critical_value` is floored at the pointwise value but is not capped
above at the Gaussian Bonferroni value because finite-sample multiplier
distributions are non-Gaussian and subject to Monte-Carlo error.

## Usage

``` r
simultaneousCIs(
  result,
  family = c("event_study", "cohort", "all_post_treatment", "custom"),
  alpha = NULL,
  contrasts = NULL,
  method = c("analytic", "bootstrap"),
  B = 1000L,
  seed = NULL,
  multiplier = c("rademacher", "mammen", "webb"),
  lambda_c = 1,
  riesz_max_iter = 5000L,
  riesz_tol = 1e-09,
  cv_time_budget = Inf
)
```

## Arguments

- result:

  A fitted object of class `"fetwfe"`, `"fetwfe_etwfe"`, `"betwfe"`, or
  `"twfeCovs"`.

- family:

  Character; one of `"event_study"`, `"cohort"`, `"all_post_treatment"`,
  or `"custom"`. See Details for each family's resolution. For
  `"twfeCovs"` objects (which fit one pooled effect per cohort with no
  per-`(g, t)` or event-time structure), only `family = "cohort"` and
  `family = "custom"` are supported (`"event_study"` and
  `"all_post_treatment"` raise an error).

- alpha:

  Numeric in `(0, 1)`; significance level. Default `NULL`, which
  inherits the fit's own `alpha` (the level its `catt_df` / displayed
  simultaneous bands were built at), so `simultaneousCIs(fit)`
  reproduces the fit's shown simultaneous bounds. Pass an explicit value
  to override.

- contrasts:

  For `family = "custom"`, a `K x num_treats` matrix whose rows give the
  `K` linear combinations of the underlying per-`(g, t)`
  treatment-effect vector (the `multcomp::glht()` convention;
  `num_treats` is the number of estimated effects, equal to `G` for
  `twfeCovs`). Ignored for the other families. Note that the `"custom"`
  family omits the cohort-probability variance term (`Sigma_2 = 0`), so
  a custom contrast that pools across cohorts in a probability-weighted
  way is anti-conservative (its band can under-cover). Only
  `family = "event_study"` carries that term, for event-time effects
  pooled across cohorts; no family adds it to a custom contrast.

- method:

  Character; how the simultaneous critical value is computed.
  `"analytic"` (default) uses the exact multivariate-normal sup-t
  quantile via
  [`mvtnorm::qmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/qmvnorm.html).
  `"bootstrap"` uses the multiplier bootstrap of Chernozhukov,
  Chetverikov & Kato (2013): it perturbs the per-unit influence
  functions and reads the sup-t critical value off the bootstrap
  distribution. The two are asymptotically equivalent; the bootstrap
  scales better to large effect families and is
  heteroskedasticity/cluster-robust by construction (it always reports
  cluster-robust per-unit standard errors, regardless of the fit's
  `se_type`). `method = "bootstrap"` supports all four families (for
  `"twfeCovs"` fits, only `"cohort"` and `"custom"` are defined). A
  second, independent multiplier stream perturbs the per-unit influence
  functions of the estimated cohort probabilities (for
  `family = "event_study"`) and of the estimated covariate means of the
  cohorts (for fits with covariates), matching the analytic variance
  `Sigma = Sigma_1 + Sigma_2 + Sigma_3` (see *Joint covariance* in
  Details). When the (full) design is **high-dimensional (`p >= NT`)** –
  where the analytic Gram inverse need not exist – the bootstrap uses
  the full-design **desparsified** construction, with per-effect
  nodewise directions. This desparsified `p >= NT` band path
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits only) generalizes the scalar debiased construction — whose
  overall-ATT coverage is validated near-nominally in simulation — to a
  family of functionals. Its family-wise coverage is likewise validated
  near-nominally (shown in a revision of Faletto (2025) in preparation;
  see
  [`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md)):
  ~0.92 over the **event-study** family (`K = 7`) at the `p >= NT`
  simulation anchor in
  [`vignette("simultaneous_cis_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/simultaneous_cis_vignette.md),
  the band sibling of the scalar result (~0.94); the cohort and
  all-post-treatment families use the same construction but were not
  separately simulated. The treatment effects in these simulations do
  not vary with the covariates. If they do, the lasso shrinks the
  estimated interactions toward zero, so `Sigma_3` is estimated too
  small and the band can under-cover. As with the scalar, validity rests
  on the sparsity / restricted-eigenvalue primitives (assumed, not
  proved), so inspect the returned `feasibility` / `converged`
  diagnostics. The desparsified path covers all four families (a
  high-dimensional `family = "event_study"` fit additionally carries the
  propensity channel `F_pi`). In the high-dimensional regime the band is
  centered on the **debiased** estimate (the high-dimensional FETWFE
  theory correction), not the post-selection bridge estimate; fixed-p
  bands center on the fit's own effect estimates. Because this
  desparsified bootstrap band is built from the empirical per-unit
  influence function – needing neither GLS whitening nor `sig_eps_sq` –
  it also accepts a high-dimensional **`gls = FALSE`** fetwfe fit
  (`calc_ses = FALSE`). `method = "analytic"` still requires valid
  analytic SEs (a `q < 1`, `gls = TRUE`, rank-satisfied fit). **Which
  method is valid at `p >= NT` is a property of the function rather than
  of this argument alone; see the "High-dimensional (`p >= NT`) bands"
  paragraph of Details, which also documents the warning such a call
  emits.**

- B:

  Integer; number of multiplier-bootstrap replicates
  (`method = "bootstrap"` only). Must be a positive integer no greater
  than `.Machine$integer.max`. Default `1000`.

- seed:

  Optional integer within `+/- .Machine$integer.max`. If supplied, the
  bootstrap draws are reproducible (the ambient random-number stream is
  saved and restored around them). If `NULL` (default), the draws come
  from the ambient generator, so results vary run to run. Ignored when
  `method = "analytic"`.

- multiplier:

  Character; the multiplier-weight distribution for the bootstrap:
  `"rademacher"` (default, `+/-1`), `"mammen"` (the Mammen 1993
  two-point distribution), or `"webb"` (the Webb 2013 six-point
  distribution, preferred with very few clusters). Ignored when
  `method = "analytic"`.

- lambda_c, riesz_max_iter, riesz_tol:

  Controls for the high-dimensional (`p >= NT`) bootstrap, where each
  effect's debiasing direction is a nodewise (desparsified-lasso)
  `riesz_lasso()` solve. `lambda_c` is the leading constant of the
  penalty `lambda_node = lambda_c * max(|a|) * sqrt(log p / N)`: either
  a single finite positive number (the default `1.0` = theory scale) or
  the string `"cv"`, which selects the constant **per fit** by
  cross-validation (on the overall-ATT direction, so one constant serves
  every band effect; \#295). **Smaller fixed values can leave directions
  infeasible (a warning fires and those bands are unreliable).** The
  default stays the fixed `1.0`; the family-wise coverage validated in
  simulation used the `"cv"` selector (`lambda_c` ~ 0.54, feasibility
  1.0). `riesz_max_iter` must be a single positive integer no greater
  than `.Machine$integer.max` (default `5000L`), and `riesz_tol` must be
  a single finite positive number (default `1e-9`). All three are
  unused, but still validated, unless `result` is a
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit with `p >= NT` and `method = "bootstrap"`.

- cv_time_budget:

  Numeric; a wall-clock backstop (in seconds) for the `lambda_c = "cv"`
  cross-validation. `Inf` (the default) leaves selection fully
  deterministic / reproducible; a finite value stops the CV early and
  falls back to the theory scale (`lambda_c = 1.0`) with a warning, so
  an adversarial high-dimensional draw cannot spin indefinitely. Whether
  a finite budget fires depends on machine speed, so the result can too.
  Unused, but still validated, unless `result` is a
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit with `p >= NT`, `method = "bootstrap"`, and `lambda_c = "cv"`.

## Value

An object of S3 class `"simultaneous_cis"`: a list with

- ci:

  A data frame with columns `effect`, `estimate`, `simultaneous_ci_low`,
  `simultaneous_ci_high`, `pointwise_ci_low`, `pointwise_ci_high` (one
  row per effect in the family).

- adjusted_p_values:

  Numeric vector of length `K`: the single-step multiplicity-adjusted
  (family-wise) p-value for each effect, the dual of the simultaneous
  band up to numerical integration error (a coefficient lies outside the
  `(1 - alpha)` band when its adjusted p-value is `< alpha`, though
  boundary statistics can occasionally fall on opposite sides due to
  `GenzBretz` integration error). Computed via
  [`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html)
  over the same correlation matrix the band uses (or, in the
  conservative fallback described in Details, the Bonferroni adjustment
  `min(1, K * pointwise_p)`). `NA` for degenerate effects. (#200)

- critical_value:

  The simultaneous critical value `c_{1 - alpha}` (or, in the
  conservative fallback described in Details, the Bonferroni critical
  value `qnorm(1 - alpha/(2K))`).

- pointwise_critical_value:

  `qnorm(1 - alpha/2)`, for reference.

- bonferroni_critical_value:

  `qnorm(1 - alpha/(2K))`, for reference.

- family:

  The requested family (character).

- alpha:

  The significance level used.

- K:

  The number of effects in the family (integer).

For `method = "bootstrap"` the list additionally carries `method`, `B`,
`seed`, `multiplier`, and `regime` (`"fixed-p"` or
`"high-dimensional"`); the `critical_value` is the bootstrap sup-t
quantile and the standard errors backing `ci` are the cluster-robust
per-unit ones (so for a non-`cluster` fit the bootstrap band may differ
from the analytic homoskedastic band). A `"high-dimensional"` fit
additionally carries per-effect `feasibility`, `converged`, and
`lambda_node` (the nodewise-direction diagnostics), plus `lambda_c` (the
leading constant used) and `lambda_c_selection` (`"fixed"` or `"cv"`).
When `lambda_c = "cv"` it also carries `lambda_cv`, the cross-validation
diagnostics (the grid, the per-grid feasibility flags and CV losses, and
whether the theory-scale fallback fired).

## Details

**Family resolution and `K`.** `"event_study"` resolves to one effect
per post-treatment event time `e` from 0 to `T - 2` that at least one
cohort reaches (`K <= T - 1`); `"cohort"` to one effect per treated
cohort (`K = G`); `"all_post_treatment"` to one effect per `(g, t)` cell
(`K = num_treats`); `"custom"` to the `K = nrow(contrasts)`
user-supplied contrasts. For `"twfeCovs"` fits, only `"cohort"` and
`"custom"` are supported.

**Joint covariance.** The `K x K` covariance
`Sigma = Sigma_1 + Sigma_2 + Sigma_3` is reconstructed at call time from
the fit's stored slots (design matrix, selected support, `theta_hat` /
`beta_hat`, `cohort_probs_overall`, `sig_eps_sq`). `Sigma_1` is the
regression-coefficient piece. `Sigma_2` is the cohort-probability piece,
which is non-zero only for `family = "event_study"`, whose effects pool
across cohorts weighted by the estimated cohort probabilities. `Sigma_3`
is the piece from the estimated covariate means of the cohorts, which is
0 without covariates (see `att_se` in
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).
A cohort with a single unit adds nothing to `Sigma_3`, so the intervals
for its effects are too narrow if they vary with the covariates. The
three pieces generalize the package's per-point variance machinery (the
same machinery
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
uses). By construction `sqrt(diag(Sigma))` equals the package's existing
per-point standard errors for the corresponding effects. The `Sigma`
blocks are not persisted on the fit; re-derivation is sub-second.

**Degenerate effects.** On every band built from the selected support,
which is every band but the desparsified one a high-dimensional
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
fit gets under `method = "bootstrap"`, an effect whose entire
contribution to that support is zeroed by the bridge penalty has a
standard error of exactly 0 by construction, so its simultaneous and
pointwise CIs collapse to a point at the estimate and it is excluded
from the joint correlation matrix. A signed `"custom"` contrast whose
weights cancel on that support is degenerate too: its estimate and
standard error are exactly 0 or rounding error, so which side of zero
its point-sized interval falls on carries no information, and its `NA`
adjusted p-value is the signal.

**High-dimensional (`p >= NT`) bands.** One route out of the four is
uniformly valid: a
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
fit under `method = "bootstrap"`. That is the full-design desparsified
multiplier bootstrap band, whose family-wise coverage is near nominal in
simulations whose treatment effects do not vary with the covariates
(shown in a revision of Faletto (2025) in preparation; see
[`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md);
the `method` entry says what can happen if they do).

Every other `p >= NT` combination returns the fixed-`p`
**post-selection** band on the selected support instead, and that band
is not valid there: a \#308 coverage study measures it at roughly 0.09
against 0.95 nominal, **even when the selected support is
low-dimensional**, because the bridge shrinks the band center toward
zero and the post-selection standard error understates variability.
Sparsity does not rescue it; only debiasing does. Concretely this covers
a
non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
fit (e.g.
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md))
on **either** method – the desparsified construction is
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)-only,
so no valid high-dimensional band exists for those estimators – and a
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
fit on the `method = "analytic"` **default**, where the remedy is simply
to pass `method = "bootstrap"`.

The band is still returned rather than replaced by an error, but every
such call **emits a warning** naming the applicable remedy. The warning
is a classed condition, `"fetwfe_highdim_postselection_band"`, so it can
be caught or muffled precisely:


    withCallingHandlers(
      simultaneousCIs(fit),
      fetwfe_highdim_postselection_band = function(w) invokeRestart("muffleWarning")
    )

[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
signals the same condition, for the same reason. It does **not** fire at
fit time (a `ci_type = "simultaneous"` fit is silent), nor inside
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), or
[`plot()`](https://rdrr.io/r/graphics/plot.default.html), all three of
which muffle it; instead, on `p >= NT` fits with computed standard
errors (including `ci_type = "pointwise"` fits),
[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) render a two-line
post-selection caveat under their CATT preview and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) renders the
same two-line caveat as its ggplot caption when intervals are drawn (see
[`plot.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.fetwfe.md)).
It also does not fire on the `p >= NT` all-zero-support path, which
returns a degenerate band and carries its own (#304) condition already.

A `gls = FALSE` (`calc_ses = FALSE`) high-dimensional
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
fit has no analytic standard errors at all, so `method = "analytic"`
errors there rather than warning; `method = "bootstrap"` still works,
because the desparsified band is built from the empirical per-unit
influence function.

**Theoretical grounding.** Fixed-dimensional asymptotic Gaussianity
guarantees joint asymptotic normality (for fixed-weight and two-sample
cohort-weight linear combinations, scalar results are Theorems
6.4(a)–(b) and D.2(b) of Faletto 2025; joint normality follows by the
Cramer-Wold device). For the cohort sample proportions that the package
uses as weights, the errors behind `Sigma_1`, `Sigma_2` and `Sigma_3`
are asymptotically uncorrelated (shown in a revision of Faletto (2025)
in preparation; see
[`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md)).

**Conservative fallback.** The function falls back to
Bonferroni-corrected pointwise CIs only when the fit was made with
`se_type = "conservative"` and without `indep_counts`, under the default
`method = "analytic"`: the Cauchy-Schwarz upper bound used for the
conservative scalar SE does not generalize to a `K x K` covariance
matrix. It then emits a brief
[`message()`](https://rdrr.io/r/base/message.html), and
`$critical_value` is the Bonferroni value. Two cases are handled before
this branch: a fit without standard errors stops, and an all-zeroed
support returns the degenerate band.

**Numerical integration.** The critical value is computed via
[`mvtnorm::qmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/qmvnorm.html) and
the dual adjusted p-values via
[`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html)
using
[`mvtnorm::GenzBretz()`](https://rdrr.io/pkg/mvtnorm/man/algorithms.html)
with `maxpts` scaled to the non-degenerate family size `m` as
`min(25000 * m, 2000000)` (raised to `min(4 * maxpts, 2000000)` as the
initial critical-value budget when `m < 8` and `abseps < 1e-3`, i.e.,
for `alpha < 0.04`). The absolute error tolerance `abseps` is
`min(1e-3, alpha / 40)` for `m < 8` and `min(1e-3, alpha / 10)` for
`m >= 8` in `qmvnorm()` (which retains its default probit-scale
`ptol = 0.001`; even when integrals converge within `abseps`, `ptol` can
leave a residual of up to about 0.04% on the critical value), and
adaptively `min(1e-3, max(1e-4, m * p / 10))` for each adjusted p-value,
where `p` is the effect's pointwise p-value (this tightens below `1e-3`
only where the Bonferroni bound `m * p < 0.01`, flooring at `1e-4`).
Completion status is checked for the critical value (via `qmvnorm()`'s
status message and a verification `pmvnorm()` call at the returned
quantile, which also checks that the tail-probability deviation
`|P(max |Z| <= q) - (1 - alpha)|` is at most
`2 * min(1e-3, alpha / 10)`) and for each adjusted-p-value integral
(`qmvnorm()`'s internal evaluations are not checked). A critical-value
tolerance or deviation miss, or an adjusted-p-value integral that stops
short of `abseps`, is retried once at 4 times its initial budget (capped
at `2000000`, so up to `min(16 * 25000 * m, 2000000)` for small-`m`
critical values below `alpha = 0.04`); nothing is retried when the
initial budget is already at the `2000000` cap, and `pmvnorm()` calls
are not retried on non-tolerance failure statuses (such as a
non-positive-semidefinite correlation matrix; `qmvnorm()` retries below
the cap on any non-normal `qmvnorm()` status or invalid quantile). On a
critical-value retry, when both attempts complete normally with a finite
non-negative quantile, the larger quantile is kept (reducing far-tail
downward bias from `GenzBretz()`); if no finite non-negative quantile is
returned, the critical value falls back to the conservative Bonferroni
value. If any checked integration still fails to complete within
tolerance (for the critical value, when neither attempt meets
tolerance), a single classed warning of class
`"fetwfe_mvtnorm_tolerance"` is signaled (which callers can catch or
muffle with `withCallingHandlers(..., fetwfe_mvtnorm_tolerance = ...)`,
and which becomes an error under `options(warn = 2)`). Below
`alpha = 0.01`, a family of a few dozen effects can take from seconds to
minutes per call, and small families can also trigger this warning at
extreme tails such as `alpha = 1e-4`. For `alpha` between `1e-4` and
`0.001` on families of a few dozen effects, the analytic band can still
sit 0.5%–1% narrow with or without a warning (and at `alpha = 1e-4` the
warning can miss roughly half of under-covering draws); at extreme tails
such as `alpha = 1e-6`, bands can sit roughly 2%–3% narrow with true
family-wise error rate around double `alpha`.
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) recompute the
event-study band each time they are called, and
`simultaneousCIs(..., method = "bootstrap")` avoids multivariate-normal
integration. The critical value and adjusted p-values are then kept
within their exact bounds: `[qnorm(1 - alpha/2), qnorm(1 - alpha/(2m))]`
for the critical value, and `[p, min(1, m * p)]` for each effect's
adjusted p-value. `mvtnorm` is an `Imports` dependency (as of version
1.16.0, when simultaneous bands became the default reported confidence
interval; see the `ci_type` argument of
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).
The function uses it only when `K > 1` and the conservative fallback
does not apply (the `K = 1` and fallback paths bypass the dependency),
and retains a defensive [`stop()`](https://rdrr.io/r/base/stop.html)
with an actionable message if it is somehow unavailable (e.g., a
corrupted install).

**Determinism contract.** Under `method = "analytic"` (and under
`method = "bootstrap"` when an explicit `seed` is passed), the function
is deterministic in its inputs: the same fit plus the same `family`,
`alpha`, and `contrasts` always produces the same critical value and
adjusted p-values across calls. (Under `method = "bootstrap"` with the
default `seed = NULL`, each call draws from and advances the caller's
RNG; see `seed` above.) For `method = "analytic"`, determinism is
achieved by wrapping the internal `mvtnorm` calls with a save/restore of
the caller's `.Random.seed` and applying a fixed internal `set.seed(1L)`
before the critical-value integration and again before each
adjusted-p-value integration (so adjusted p-values do not vary with
`alpha`, and tied standardized statistics receive identical adjusted
p-values). On both deterministic paths (`method = "analytic"`, or
`method = "bootstrap"` with a non-`NULL` `seed`), the function does NOT
mutate the caller's `.Random.seed` (the save/restore via
[`on.exit()`](https://rdrr.io/r/base/on.exit.html) leaves the caller's
RNG state identical pre- and post-call), matching
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)'s
internal cross-validation helper. Users do not need to call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before
`simultaneousCIs()` to get reproducible results, and downstream
RNG-using code observes no perturbation.

## References

Chernozhukov, V., Chetverikov, D., & Kato, K. (2013). Gaussian
Approximations and Multiplier Bootstrap for Maxima of Sums of
High-Dimensional Random Vectors. *The Annals of Statistics* 41(6),
2786-2819.

Faletto, G. (2025). Fused Extended Two-Way Fixed Effects for
Difference-in-Differences with Staggered Adoptions. arXiv:2312.05985.

Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous Inference in
General Parametric Models. *Biometrical Journal* 50(3), 346-363.

## See also

[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
for the event-study accessor (which reports the `family = "event_study"`
simultaneous band by default, or pointwise Wald intervals when
`ci_type = "pointwise"`).

## Examples

``` r
# \donttest{
  coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
  sim <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
  fit <- fetwfeWithSimulatedData(sim)
  sci <- simultaneousCIs(fit, family = "event_study", alpha = 0.05)
  print(sci)
#> Parametric simultaneous (1 - alpha) confidence intervals
#> Family: event_study, K = 5, alpha = 0.05
#> Simultaneous critical value: 2.4517 (pointwise 1.9600, Bonferroni 2.5758)
#> 
#>  effect estimate simultaneous_ci_low simultaneous_ci_high pointwise_ci_low
#>      e0 0.000000           0.0000000             0.000000        0.0000000
#>      e1 1.157021           0.6975648             1.616476        0.7897129
#>      e2 3.361833           2.8341985             3.889468        2.9400204
#>      e3 3.804253           2.9751566             4.633349        3.1414394
#>      e4 5.709415           4.7953975             6.623433        4.9787121
#>  pointwise_ci_high
#>           0.000000
#>           1.524328
#>           3.783646
#>           4.467066
#>           6.440118
# }
```
