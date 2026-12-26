# Standard errors in fetwfe: the variance decomposition and se_type

``` r

library(fetwfe)
```

This vignette explains how
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
and
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
compute their standard errors and how the bridge penalty `lambda` is
chosen. All four estimators share the same inferential machinery. We’ll
use
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
for the running example.

For family-wise **simultaneous confidence bands**
([`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md))
and the zero-effect test based on selection consistency, see the
companion vignette
[`vignette("simultaneous_cis_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/simultaneous_cis_vignette.md).

## Tight Gaussian confidence intervals

By default, the overall ATT standard error in `att_se` uses the tight
Gaussian variance, building on the asymptotic normality results of
Faletto (2025, [arXiv:2312.05985](https://arxiv.org/abs/2312.05985)).
Under the $`\sqrt{NT}`$-scaling used in Faletto (2025), we can write the
combined ATT variance as the sum of two pieces,

``` math
V_1 \;=\; \sigma_\varepsilon^2 \, \boldsymbol{\alpha}^\top \boldsymbol{\Sigma}^{-1} \boldsymbol{\alpha},
\qquad
V_2 \;=\; v_\psi(\boldsymbol{\beta}_0, \mathcal{S}).
```

Here $`V_1`$ is the regression coefficient variance contribution from
Kock (2013), and $`V_2`$ is the propensity score variance contribution.
When cohort probabilities are estimated from the same sample using
sample proportions (or another outcome-free influence-function
propensity score estimator), the regression and propensity-score noise
terms are asymptotically orthogonal, so the same-data confidence
interval is asymptotically Gaussian with variance $`V_1 + V_2`$—matching
the independent-data variance in Theorem 6.4(b) of Faletto (2025).

Not everything the package relies on is in the arXiv version of the
paper yet. In arXiv v4 of Faletto (2025), Theorem 6.4(b) shows that the
variance is exactly $`V_1 + V_2`$ when the cohort weights come from an
independent sample. When the weights are estimated on the same data,
Theorems 6.4(c) and C.1(h) give the conservative bound below. Three
results the package relies on come from a revision of the paper. Since
that revision is in preparation, the package’s documentation states them
without theorem numbers:

- $`V_1 + V_2`$ is also exact for weights estimated on the same data by
  an outcome-free estimator. That’s why it’s the default.
- The theory and simulations behind the high-dimensional ($`p \geq NT`$)
  debiased interval and bootstrap bands.
- The bounds $`\sigma_{\max} \le \sqrt{6}`$ and
  $`\sigma_{\min} \geq 1 / (T \sqrt{2T})`$ for the event-study fusion
  penalty.

One scaling detail is worth flagging up front. In Faletto (2025), the
variance estimator $`\hat{v}_N`$ (which converges in probability to
$`V_1 + V_2`$) is scaled by $`NT`$, matching the $`\sqrt{NT}`$-scaled
asymptotic distribution. On the fitted object, the package stores
unit-scaled counterparts under `result$internal$variance_components`:
`V_1` and `V_2` correspond to $`V_1 / T`$ and $`V_2 / T`$, with
`V_1 = N * att_var_1` and `V_2 = N * att_var_2`, and their sum is the
unit-scaled variance estimator $`\tilde{v}_N := \hat{v}_N / T`$. That
gives `(V_1 + V_2) / N = att_var_1 + att_var_2 = att_se^2`. Concretely,
the package returns

``` math
\widehat{\text{SE}}(\hat{\tau}_{\text{ATT}})
\;=\;
\sqrt{\widehat{\text{Var}}_1 + \widehat{\text{Var}}_2}
\;=\;
\sqrt{\tilde{v}_N \,/\, N}
\;=\;
\sqrt{\hat{v}_N \,/\, (NT)},
```

and the Wald confidence interval from Section 6.3 of Faletto (2025) is

``` math
\text{CI}_N(\hat{v}_N;\,\alpha)
\;=\;
\left[\,
\hat{T}_N \;\pm\; z_{1 - \alpha/2}\,\sqrt{\hat{v}_N \,/\, (NT)}
\,\right]
\;=\;
\left[\,
\hat{T}_N \;\pm\; z_{1 - \alpha/2}\,\sqrt{\tilde{v}_N \,/\, N}
\,\right].
```

The per-cohort standard errors in `catt_ses` use only the first variance
piece, described in the regression coefficient variance section below,
and the `catt_df` intervals are built from them. Under the default
`ci_type = "simultaneous"`, those bounds come from the cohort-family
simultaneous band instead of `estimate ± z * se`.

### Which propensity score estimators satisfy the orthogonality condition?

Asymptotic orthogonality between the regression and propensity-score
variance terms holds whenever the cohort weight estimator
$`\widehat{\boldsymbol{\psi}}_N`$ has an i.i.d. unit-level
influence-function representation depending only on
$`(W_i, \boldsymbol{X}_i)`$ (and not on outcome residuals). That covers
every standard parametric or semi-parametric propensity score estimator:

- **Cohort sample proportions** $`\widehat{\pi}_g = N_g / N`$—the
  package’s default propensity score estimator. Out of the box, the
  tight Gaussian CI is asymptotically exact.
- **Multinomial-logit MLE** for $`P(W = g \mid \boldsymbol{X})`$.
- **Any GLM** fit by maximum likelihood on $`W \mid \boldsymbol{X}`$.
- **Kernel or series regression** of $`\mathbf{1}\{W = g\}`$ on
  $`\boldsymbol{X}`$.

The condition fails for **Robins-Rotnitzky-style augmented doubly-robust
estimators**, which inject outcome residuals into the propensity
weights. The package doesn’t ship an estimator of that kind and doesn’t
yet accept user-supplied propensity weights.

### The conservative fallback (`se_type = "conservative"`)

You can pass `se_type = "conservative"` to switch `att_se` to the
Cauchy-Schwarz upper bound, which arXiv v4 of Faletto (2025) proves for
cohort weights estimated on the same data (Theorems 6.4(c) and C.1(h)):

``` math
\widehat{\text{SE}}(\hat{\tau}_{\text{ATT}})
\;=\;
\sqrt{\widehat{\text{Var}}_1 + \widehat{\text{Var}}_2 + 2\sqrt{\widehat{\text{Var}}_1\,\widehat{\text{Var}}_2}}.
```

Because `"default"` is exact for outcome-free estimators (see the note
above), `"conservative"` is only needed when a cohort weight estimator
uses outcome residuals and may correlate with regression noise, or if
you want to compare against the conservative Cauchy-Schwarz bound
directly (see
[`?fetwfe`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).

## The two variance components

Both pieces of the combined ATT variance are estimated during fitting
and stored under `result$internal$variance_components`.

### Regression coefficient variance ($`V_1`$)

The regression coefficient piece is

``` math
\widehat{\text{Var}}_1
\;=\;
\frac{\sigma_\varepsilon^2}{NT}\;\psi_{\text{att}}^\top \widehat G^{-1} \psi_{\text{att}},
```

where $`\widehat G = \frac{1}{NT} X_{\widehat{S}}^\top X_{\widehat{S}}`$
is the scaled Gram matrix of the centered design $`X_{\widehat{S}}`$
(defined in the cluster-robust section below) on the selected support
$`\widehat{S}`$, and $`\psi_{\text{att}}`$ encodes the cohort-weighted
ATT contrast. The per-cohort standard errors in `catt_ses` have the same
form, with a cohort selector $`\psi_g`$ in place of
$`\psi_{\text{att}}`$.

The package stores $`\widehat{\text{Var}}_1`$ as
`result$internal$variance_components$att_var_1`, and its unit-scaled
package counterpart as `result$internal$variance_components$V_1`, where
`V_1 = N * att_var_1`.

### Propensity score variance ($`V_2`$)

The propensity score piece captures the variability from estimating the
cohort membership probabilities $`\widehat{\pi}_g`$. It scales like
$`1/N`$ and doesn’t depend on the regression residuals. The package
stores $`\widehat{\text{Var}}_2`$ as
`result$internal$variance_components$att_var_2`, and its unit-scaled
package counterpart as `result$internal$variance_components$V_2`, with
`V_2 = N * att_var_2`.

### Combined variance: `tilde_v_N` and the paper’s catalog

The unit-scaled total variance
$`\tilde{v}_N = N \cdot \widehat{\text{Var}}(\hat{T}_N)`$ is stored as
`result$internal$variance_components$tilde_v_N`. Using the unit-scaled
package slots `V_1` and `V_2`, `tilde_v_N` equals `V_1 + V_2` under
`se_type = "default"` and `se_type = "cluster"`, and equals
`V_1 + V_2 + 2 * sqrt(V_1 * V_2)` under `se_type = "conservative"`
(without `indep_counts`; see below). The $`NT`$-scaled paper quantity
`hat_v_N = T * tilde_v_N` is stored alongside it.

Faletto (2025) catalogs six variance estimators. The package exposes the
four that apply to the ATT (the other two apply to the conditional ATT,
$`\text{CATT}(x)`$):

| Slot | Faletto (2025) location | Meaning |
|----|----|----|
| `tilde_v_N_C` | Appendix E.2 | Fixed-$`\pi`$ exact (no propensity score noise) |
| `tilde_v_N_C_pi_hat` | Appendix E.2 | Random-$`\pi`$ tight Gaussian (exact; see the note above) |
| `tilde_v_N_C_pi_hat_cons` | Appendix E.2 | Random-$`\pi`$ conservative (Cauchy-Schwarz) |
| `tilde_v_N_cons` | Appendix C, Theorem C.1(h) | Subgaussian conservative bound |

By default, `att_se` comes from `tilde_v_N_C_pi_hat` via
`sqrt(tilde_v_N_C_pi_hat / N)`. Setting `se_type = "conservative"`
switches `att_se` to `tilde_v_N_C_pi_hat_cons`. When you pass
`indep_counts` for the two-sample regime, the exact two-sample formula
`tilde_v_N_C_pi_hat` applies under every `se_type`. So `"conservative"`
returns the same `att_se` as `"default"`, while `"cluster"` still swaps
in the cluster-robust sandwich for $`\widehat{\text{Var}}_1`$ (see the
cluster-robust section below).

### A running example

We’ll use the following small simulated panel and its default fit for
the cluster-robust comparison below.

``` r

set.seed(2026)
sim_coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
# sim_coefs was built without a seed, so draw from the ambient generator
# (seeded just above); seed = NA selects the ambient generator silently.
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

## Experimental cluster-robust standard errors (`se_type = "cluster"`)

The default standard errors rely on the model-based error structure of
Assumption F1 (homoskedastic idiosyncratic noise and a unit random
effect) and the i.i.d.-units condition of Assumption F2 in Faletto
(2025). In applied DiD work, you might reasonably worry that those
assumptions don’t hold:

- **Within-unit serial correlation beyond the random effect.** The unit
  random effect $`c_i`$ absorbs only a single time-constant shift per
  unit and doesn’t model serial correlation in the idiosyncratic shocks.
  Bertrand, Duflo, and Mullainathan (2004) showed that ignoring
  within-unit serial correlation can severely understate DiD standard
  errors.
- **Heteroskedasticity across units.** Assumption F1 imposes a single
  $`\sigma_\varepsilon^2`$ across all units.
- **Higher-level clustering.** Assumption F2 treats units as i.i.d. If
  observations within a state-year or industry-year share unobserved
  shocks, a unit-level variance can be too small.

All four estimators accept an experimental `se_type = "cluster"` option:

``` r

fetwfe(..., se_type = "cluster")
```

Setting `se_type = "cluster"` replaces the model-based regression
coefficient variance $`\widehat{\text{Var}}_1`$ (`att_var_1`,
unit-scaled `V_1`) with a **unit-clustered Liang-Zeger CR1 sandwich** on
the support defined below. The propensity score variance
$`\widehat{\text{Var}}_2`$ (`att_var_2`, unit-scaled `V_2`) and the
additive combination $`V_1 + V_2`$ don’t change—only the regression
coefficient piece switches.

### The CR1 sandwich formula

Let $`\widehat{S}`$ be the bridge-selected support for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
and the full design for
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
and
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
which use no bridge penalty. Let $`X_{\widehat{S}}`$ be the
corresponding design matrix in the coordinate system where the
regression is solved (GLS-transformed for
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
and fusion-then-GLS-transformed for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)),
with its columns centered to absorb the intercept. Let
$`\widehat\varepsilon`$ be the residuals from OLS on $`\widehat{S}`$.
The cluster-robust variance matrix is

``` math
V_{\text{CR}}
\;=\;
\frac{N}{N-1}\;
(X_{\widehat{S}}^\top X_{\widehat{S}})^{-1}\;
\left(\sum_{i=1}^N X_{i\cdot\widehat{S}}^\top \widehat\varepsilon_{i\cdot} \widehat\varepsilon_{i\cdot}^\top X_{i\cdot\widehat{S}}\right)\;
(X_{\widehat{S}}^\top X_{\widehat{S}})^{-1},
```

with units $`i = 1, \dots, N`$ as clusters and an $`N/(N-1)`$
small-sample adjustment. Centering the columns of $`X_{\widehat{S}}`$
absorbs the intercept so this sandwich matches
`sandwich::vcovCL(cadjust = TRUE, type = "HC0")`.

The CATT standard error for cohort $`g`$ is
$`\sqrt{\psi_g^\top V_{\text{CR}} \psi_g}`$, with $`\psi_g`$ zero-padded
to all of $`\widehat{S}`$. The ATT regression coefficient variance is
$`\psi_{\text{att}}^\top V_{\text{CR}} \psi_{\text{att}}`$, replacing
$`\widehat{\text{Var}}_1`$ (`att_var_1`, with `V_1 = N * att_var_1`).
Because the propensity score piece $`\widehat{\text{Var}}_2`$ depends
only on empirical cohort proportions and doesn’t involve regression
residuals, it doesn’t change.

For
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
`se_type = "cluster"` requires `q < 1`, since the formula relies on the
bridge oracle property. When `q = 1` (the lasso), the cluster path
returns `NA` just like the default. Because
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
and
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
have no `q` argument, their cluster path always runs whenever the Gram
matrix is invertible.

### Why this option is experimental

The CR1 sandwich is a standard textbook estimator, and the package’s
implementation matches
[`sandwich::vcovCL()`](https://zeileis.codeberg.page/sandwich/reference/vcovCL.html)
to numerical precision on a clean panel without variable selection. Two
theoretical pieces aren’t yet proved in Faletto (2025):

- That the bridge oracle property of Theorem 6.3 still holds under the
  relaxed covariance structure that motivates cluster-robust standard
  errors.
- That the CR1 sandwich evaluated on the bridge-selected support is
  consistent for the true asymptotic variance after model selection.

Both extensions are outside the paper’s current scope. That’s why
`se_type = "cluster"` is an opt-in experimental feature. Until the
theory is in place, treat `se_type = "cluster"` as a sensitivity
check—report both `se_type = "default"` and `se_type = "cluster"`, note
any gap between them, and use the default for your main results.

### Worked cluster comparison

``` r

res_cluster <- fetwfe(
  pdata = sim_data$pdata,
  time_var = sim_data$time_var,
  unit_var = sim_data$unit_var,
  treatment = sim_data$treatment,
  covs = sim_data$covs,
  response = sim_data$response,
  sig_eps_sq = sim_data$sig_eps_sq,
  sig_eps_c_sq = sim_data$sig_eps_c_sq,
  se_type = "cluster"
)

c(
  default = res_default$att_se,
  cluster = res_cluster$att_se
)
#>   default   cluster 
#> 0.1048014 0.1040976
```

On this simulated panel, the two standard errors are close by
construction. Because the data-generating process satisfies Assumptions
F1 and F2, the model-based SE is already valid and the cluster-robust SE
estimates the same underlying variance. Under a serially correlated DGP,
heteroskedasticity, or higher-level clustering, the cluster-robust SE
will typically be larger.

The [`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) methods label the
standard error so you can tell which option produced it:

``` r

print(res_cluster)
#> Fused Extended Two-Way Fixed Effects Results
#> ===========================================
#> 
#> Overall Average Treatment Effect (ATT):
#>   Estimate:   -0.8299
#>   Std. Error (cluster-robust): 0.1041
#>   P-value:    1.557e-15
#>   Selected:   TRUE
#>   95% CI:    [-1.0339, -0.6259]
#> 
#> Cohort Average Treatment Effects (CATT) [simultaneous 95% CI]:
#>  cohort   estimate         se     ci_low    ci_high      p_value selected
#>       2 -0.4098883 0.06057451 -0.5451167 -0.2746598 2.635440e-11     TRUE
#>       3 -1.6758998 0.13059071 -1.9674346 -1.3843650 1.068251e-37     TRUE
#>       4  0.0000000 0.00000000  0.0000000  0.0000000           NA    FALSE
#> 
#> Event-Study Average Treatment Effects (per event time) [simultaneous 95% CI]:
#>  event_time n_cohorts   estimate        se     ci_low    ci_high      p_value
#>           0         3  0.0000000 0.0000000  0.0000000  0.0000000           NA
#>           1         3 -0.6696957 0.1162013 -0.9447706 -0.3946209 2.127210e-08
#>           2         3 -0.6696957 0.1162013 -0.9447706 -0.3946209 2.127210e-08
#>           3         2 -2.9968423 0.1908233 -3.4485646 -2.5451201 1.402198e-55
#>           4         1  0.1712946 0.2513507 -0.4237097  0.7662990 8.511056e-01
#> 
#> Model Details:
#>   Units (N)           : 120
#>   Time periods (T)    : 6
#>   Treated cohorts (G) : 3
#>   Covariates (d)      : 2
#>   Features (p)        : 62
#>   Selected size       : 26
#>   Lambda*             : 0.0122
```

The CATT standard errors and confidence intervals in `catt_df` come from
the same cluster-robust sandwich, and the CATT p-values update along
with them.

## Choosing the bridge penalty parameter `lambda`

By default,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
choose the penalty `lambda` using 10-fold cross-validation (via
[`grpreg::cv.grpreg`](https://pbreheny.github.io/grpreg/reference/cv.grpreg.html)
for `0 < q < 1`, and
[`glmnet::cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html)
for the `q = 1` lasso). You can also opt into BIC selection over the
same solver’s lambda grid by passing `lambda_selection = "bic"`.

In moderate dimensions,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
with BIC tracks CV closely, though CV still achieves higher CI coverage
for
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md).
On the
[`bacondecomp::divorce`](https://rdrr.io/pkg/bacondecomp/man/divorce.html)
dataset,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
with BIC selects 1 feature where CV selects 18, and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
selects 7 versus 16. So `"cv"` is the default and recommended choice.

Both selection paths populate `lambda_star` and `lambda_star_model_size`
the same way, and only the selection criterion differs. The CV path also
records `lambda_selection`, `cv_folds`, and `cv_seed` on the returned
object. By default, `cv_seed` is `as.integer(N * T)`, which makes
repeated calls on the same dataset reproducible without you having to
pass a seed.

To control the CV fold assignment directly, pass `cv_folds` and
`cv_seed`:

``` r

fit_cv <- fetwfe(..., cv_folds = 20L, cv_seed = 42L)
```

## References

Bertrand, M., Duflo, E., & Mullainathan, S. (2004). “How much should we
trust differences-in-differences estimates?” *Quarterly Journal of
Economics* 119(1), 249–275.

Faletto, G. (2025). “Fused Extended Two-Way Fixed Effects for
Difference-in-Differences with Staggered Adoptions.” *arXiv preprint*
[arXiv:2312.05985](https://arxiv.org/abs/2312.05985).

Kock, A. B. (2013). “Oracle Efficient Variable Selection in Random and
Fixed Effects Panel Data Models.” *Econometric Theory* 29(1), 115–152.

Liang, K.-Y., & Zeger, S. L. (1986). “Longitudinal data analysis using
generalized linear models.” *Biometrika* 73(1), 13–22.
