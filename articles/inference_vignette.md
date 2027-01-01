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
combined ATT variance as the sum of three pieces,

``` math
V_1 \;=\; \sigma_\varepsilon^2 \, \boldsymbol{\alpha}^\top \boldsymbol{\Sigma}^{-1} \boldsymbol{\alpha},
\qquad
V_2 \;=\; v_\psi(\boldsymbol{\beta}_0, \mathcal{S}),
\qquad
V_3 \;=\; v_\mu(\boldsymbol{\alpha}).
```

Here $`V_1`$ is the regression coefficient variance contribution from
Kock (2013), $`V_2`$ is the propensity score variance contribution, and
$`V_3`$ is the contribution of the estimated covariate means of the
cohorts. Without covariates, $`V_3 = 0`$. When cohort probabilities are
estimated from the same sample using sample proportions, the three
errors are asymptotically uncorrelated, so the same-data confidence
interval is asymptotically Gaussian with variance $`V_1 + V_2 + V_3`$.
That’s also the variance with cohort weights from an independent sample.

Not everything the package relies on is in the arXiv version of the
paper yet. In arXiv v4 of Faletto (2025), Theorem 6.4(b) shows that the
variance is exactly $`V_1 + V_2`$ when the cohort weights come from an
independent sample. When the weights are estimated on the same data,
Theorems 6.4(c) and C.1(h) give the conservative bound below, also
without $`V_3`$. Four results the package relies on come from a revision
of the paper. Since that revision is in preparation, the package’s
documentation states them without theorem numbers:

- The variance $`V_3`$. The theorems in arXiv v4 center the covariates
  at their population means in each cohort, while the regression has to
  use the sample means.
- $`V_1 + V_2 + V_3`$ is also exact for weights estimated on the same
  data by the cohort sample proportions. That’s why it’s the default.
- The theory and simulations behind the high-dimensional ($`p \geq NT`$)
  debiased interval and bootstrap bands.
- The bounds $`\sigma_{\max} \le \sqrt{6}`$ and
  $`\sigma_{\min} \geq 1 / (T \sqrt{2T})`$ for the event-study fusion
  penalty.

One scaling detail is worth flagging up front. In Faletto (2025), the
variance estimator $`\hat{v}_N`$ (which converges in probability to
$`V_1 + V_2 + V_3`$) is scaled by $`NT`$, matching the
$`\sqrt{NT}`$-scaled asymptotic distribution. On the fitted object, the
package stores unit-scaled counterparts under
`result$internal$variance_components`: `V_1`, `V_2`, and `V_3`
correspond to $`V_1 / T`$, $`V_2 / T`$, and $`V_3 / T`$, with
`V_1 = N * att_var_1` and so on, and their sum is the unit-scaled
variance estimator $`\tilde{v}_N := \hat{v}_N / T`$. That gives
`(V_1 + V_2 + V_3) / N = att_var_1 + att_var_2 + att_var_3 = att_se^2`.
Concretely, the package returns

``` math
\widehat{\text{SE}}(\hat{\tau}_{\text{ATT}})
\;=\;
\sqrt{\widehat{\text{Var}}_1 + \widehat{\text{Var}}_2 + \widehat{\text{Var}}_3}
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

The per-cohort standard errors in `catt_ses` use only the first and the
third variance piece, because a cohort’s own effect doesn’t depend on
the cohort weights, and the `catt_df` intervals are built from them.
Under the default `ci_type = "simultaneous"`, those bounds come from the
cohort-family simultaneous band instead of `estimate ± z * se`.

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

If the weights depend on the covariates, as they do for every estimator
on this list but the first, their errors can be correlated with the
errors in the cohort means. Then $`V_2 + V_3`$ is not enough, and a
covariance between the two has to be added. For the sample proportions
this covariance is zero.

The condition fails for **Robins-Rotnitzky-style augmented doubly-robust
estimators**, which inject outcome residuals into the propensity
weights. The package doesn’t ship an estimator of that kind and doesn’t
yet accept user-supplied propensity weights.

### The conservative fallback (`se_type = "conservative"`)

You can pass `se_type = "conservative"` to switch `att_se` to the
Cauchy-Schwarz upper bound (Theorems 6.4(c) and C.1(h) of Faletto
(2025), with $`V_3`$ added):

``` math
\widehat{\text{SE}}(\hat{\tau}_{\text{ATT}})
\;=\;
\sqrt{\widehat{\text{Var}}_1 + \widehat{\text{Var}}_3} + \sqrt{\widehat{\text{Var}}_2}.
```

Because `"default"` is exact for the sample proportions that the package
uses as weights (see the note above), you only need `"conservative"` if
you want to compare against the Cauchy-Schwarz bound. The bound holds
however the errors in the cohort weights are correlated with the other
two, so it would also cover weights that use outcome residuals (see
[`?fetwfe`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).

## The three variance components

All three pieces of the combined ATT variance are estimated during
fitting and stored under `result$internal$variance_components`.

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
ATT contrast. The regression piece of the per-cohort standard errors in
`catt_ses` has the same form, with a cohort selector $`\psi_g`$ in place
of $`\psi_{\text{att}}`$.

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

### Cohort mean variance ($`V_3`$)

The regression interacts the treatment dummies with covariates that are
centered at each cohort’s sample means $`\overline{X}_g`$. So the
estimated effect of cohort $`g`$ at time $`t`$ is an average over the
units in the sample. The average over the population differs from it by
$`(\overline{X}_g - \mu_g)^\top \rho_{gt}`$, where $`\mu_g`$ contains
the cohort’s population means and $`\rho_{gt}`$ says how the effect
changes with the covariates. This difference is of order $`1/\sqrt{N}`$,
the same order as the other two errors, so it matters no matter how many
units you have. The package estimates its variance by

``` math
\widehat{\text{Var}}_3
\;=\;
\sum_{g} \frac{1}{N_g (N_g - 1)} \sum_{i:\, W_i = g} \left( (X_i - \overline{X}_g)^\top \widehat{\varphi}_g \right)^2,
\qquad
\widehat{\varphi}_g \;=\; \sum_{t} \widehat{\omega}_{gt} \, \widehat{\rho}_{gt}.
```

Here $`\widehat{\omega}_{gt}`$ is the change in the estimated ATT if
every outcome of cohort $`g`$ at time $`t`$ rises by one unit, given the
selected support. For
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
which doesn’t select, it’s the weight of cohort $`g`$ and time $`t`$ in
the ATT.

$`\widehat{\text{Var}}_3`$ is large if the estimated effects vary
strongly with the covariates and a cohort has few units. Because
$`\widehat{\text{Var}}_3`$ is a plug-in quadratic form in the estimated
interactions, it also picks up their finite-sample estimation noise. For
unpenalized
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
under `se_type = "default"` or `"conservative"`, when treatment effects
vary little with the covariates (including when they do not vary with
the covariates at all), this biases the standard error of a cohort’s
effect upward (wider by up to about 40% on average when a cohort has
barely more units than there are covariates). When treatment effects
vary strongly with the covariates, normal intervals for cohorts with few
units instead under-cover (from estimating the cohort’s covariate
variance on few degrees of freedom). With `se_type = "cluster"`,
intervals for cohorts with few units under-cover in both regimes. These
finite-sample errors vanish as cohort sizes grow.
$`\widehat{\text{Var}}_3`$ is 0 without covariates, when no interaction
between treatment and covariates survives selection, and for
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
whose model has no such interactions. A cohort with a single unit also
contributes 0, because one unit can’t show how much the covariates vary
within its cohort. So the standard error of that cohort’s effect leaves
this error out, and [`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) name the cohort in a
note.

The package stores $`\widehat{\text{Var}}_3`$ as
`result$internal$variance_components$att_var_3`, and its unit-scaled
package counterpart as `result$internal$variance_components$V_3`, with
`V_3 = N * att_var_3`.

### Combined variance: `tilde_v_N` and the paper’s catalog

The unit-scaled total variance
$`\tilde{v}_N = N \cdot \widehat{\text{Var}}(\hat{T}_N)`$ is stored as
`result$internal$variance_components$tilde_v_N`. Using the unit-scaled
package slots `V_1`, `V_2`, and `V_3`, `tilde_v_N` equals
`V_1 + V_2 + V_3` under `se_type = "default"` and `se_type = "cluster"`,
and equals `(sqrt(V_1 + V_3) + sqrt(V_2))^2` under
`se_type = "conservative"` (without `indep_counts`; see below). The
$`NT`$-scaled paper quantity `hat_v_N = T * tilde_v_N` is stored
alongside it.

Faletto (2025) catalogs six variance estimators. The package exposes the
four that apply to the ATT (the other two apply to the conditional ATT,
$`\text{CATT}(x)`$):

| Slot | Faletto (2025) location | Meaning |
|----|----|----|
| `tilde_v_N_C` | Appendix E.2 | Fixed-$`\pi`$ exact (no propensity score noise) |
| `tilde_v_N_C_pi_hat` | Appendix E.2 | Random-$`\pi`$ tight Gaussian (exact; see the note above) |
| `tilde_v_N_C_pi_hat_cons` | Appendix E.2 | Random-$`\pi`$ conservative (Cauchy-Schwarz) |
| `tilde_v_N_cons` | Appendix C, Theorem C.1(h) | Subgaussian conservative bound |

All four include `V_3`, which the formulas in arXiv v4 leave out.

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
the support defined below. The other two variances and the additive
combination $`V_1 + V_2 + V_3`$ don’t change—only the regression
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

The regression coefficient variance of the ATT is
$`\psi_{\text{att}}^\top V_{\text{CR}} \psi_{\text{att}}`$, replacing
$`\widehat{\text{Var}}_1`$ (`att_var_1`, with `V_1 = N * att_var_1`).
For the CATT of cohort $`g`$ it’s $`\psi_g^\top V_{\text{CR}} \psi_g`$,
with $`\psi_g`$ zero-padded to all of $`\widehat{S}`$. Because
$`\widehat{\text{Var}}_2`$ and $`\widehat{\text{Var}}_3`$ don’t involve
regression residuals, they don’t change.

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
#> 0.3944849 0.3944028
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
#>   Estimate:   -0.5751
#>   Std. Error (cluster-robust): 0.3944
#>   P-value:    0.1448
#>   Selected:   TRUE
#>   95% CI:    [-1.3482, 0.1979]
#> 
#> Cohort Average Treatment Effects (CATT) [simultaneous 95% CI]:
#>  cohort   estimate         se      ci_low     ci_high      p_value selected
#>       2 -0.2932887 0.09287904 -0.51503357 -0.07154387 0.0047617830     TRUE
#>       3 -2.3716746 0.58765270 -3.77467103 -0.96867820 0.0001632098     TRUE
#>       4  1.8250140 0.79867144 -0.08178084  3.73180894 0.0654196037     TRUE
#> 
#> Event-Study Average Treatment Effects (per event time) [simultaneous 95% CI]:
#>  event_time n_cohorts   estimate        se     ci_low    ci_high      p_value
#>           0         3  0.5305840 0.2866345 -0.1823243  1.2434924 2.196129e-01
#>           1         3 -0.5988872 0.4140574 -1.6287178  0.4309434 4.424569e-01
#>           2         3 -0.3743393 0.4580327 -1.5135438  0.7648652 8.559152e-01
#>           3         2 -3.6261058 0.6172371 -5.1612784 -2.0909333 1.281161e-08
#>           4         1  0.4891180 0.4210551 -0.5581169  1.5363529 6.384310e-01
#> 
#> Model Details:
#>   Units (N)           : 120
#>   Time periods (T)    : 6
#>   Treated cohorts (G) : 3
#>   Covariates (d)      : 2
#>   Features (p)        : 62
#>   Selected size       : 29
#>   Lambda*             : 0.0116
```

The CATT standard errors and confidence intervals in `catt_df` use the
same cluster-robust sandwich, and the CATT p-values update along with
them.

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
