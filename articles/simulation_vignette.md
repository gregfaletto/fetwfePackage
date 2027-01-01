# Simulation Vignette for FETWFE: From Coefficients to True Treatment Effects

``` r

# Load necessary libraries
library(fetwfe)
```

## Introduction

This vignette walks through how to run simulation studies with
[fetwfe](https://gregfaletto.github.io/fetwfePackage/). Using
[`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md),
[`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md),
[`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md),
and
[`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md),
you can generate coefficient vectors that satisfy
difference-in-differences assumptions (such as conditional parallel
trends) and FETWFE’s sparsity structure, simulate panel data, fit the
estimator, and compare your estimates against the known truth.

The setup follows the simulation study design in [Faletto
(2025)](https://arxiv.org/abs/2312.05985). You can skim Section 7 of the
paper if you want more background on the data-generating process.

## Basic simulation workflow

Let’s walk through a complete simulation pipeline piece by piece.

### Generate simulation coefficients

[`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
returns an object of class `"FETWFE_coefs"` containing the coefficient
vector and its simulation settings. You can also pass `fusion_structure`
(either `"cohort"`, the default, or `"event_study"`, mirroring
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md))
to control the basis in which the true treatment effects are sparse. See
[`vignette("fusion_structure_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/fusion_structure_vignette.md)
for details on both structures.

Here we’ll set:

- **`G`** (number of treated cohorts) = 3
- **`T`** (number of time periods) = 4
- **`d`** (number of covariates) = 2
- **`density`** (sparsity level) = 0.1
- **`eff_size`** (effect size multiplier) = 2

``` r

# Generate the coefficient object for simulation
sim_coefs <- genCoefs(
  G         = 3, 
  T         = 4, 
  d         = 2, 
  density   = 0.1, 
  eff_size  = 2, 
  seed      = 101
)
```

For more on what these parameters control, see Section 7 of [Faletto
(2025)](https://arxiv.org/abs/2312.05985).

### Simulate panel data

Next, we pass the coefficient object to
[`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
to generate a panel data set with:

- `N` units, each assigned to a cohort
- Time-invariant covariates drawn from a chosen distribution
- Outcomes across periods 1 through `T`, generated from our simulated
  coefficients

Here we’ll use `N = 60` units, observation noise variance
`sig_eps_sq = 1`, unit random-effect variance `sig_eps_c_sq = 1`, and
the default `"gaussian"` covariate distribution:

``` r

# Simulate panel data based on the coefficients
sim_data <- simulateData(
  sim_coefs,
  N = 60,
  sig_eps_sq = 1,
  sig_eps_c_sq = 1,
  distribution = "gaussian",
  seed = 101
  )
```

The simulated panel data frame is stored in `sim_data$pdata`. Let’s take
a quick look:

``` r

head(sim_data$pdata)
#>   time   unit treatment           y       cov1      cov2
#> 1    1 unit01         0  0.02251541  0.4061679 0.1262211
#> 2    2 unit01         0  0.00124475  0.4061679 0.1262211
#> 3    3 unit01         0 -1.40425960  0.4061679 0.1262211
#> 4    4 unit01         0 -0.71734649  0.4061679 0.1262211
#> 5    1 unit02         0  0.22410606 -0.5242428 0.8761651
#> 6    2 unit02         0  0.23380527 -0.5242428 0.8761651
```

### Run the FETWFE estimator on simulated data

Now we can fit the estimator with
[`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md).
(You’d get the exact same result by unpacking `sim_data` and passing its
pieces to
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md).
[`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md)
is just a convenience wrapper that handles that wiring for you.)

``` r

result <- fetwfeWithSimulatedData(sim_data)
```

You can inspect `result` the same way you inspect an object returned by
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md):

``` r

summary(result)
#> Summary of Fused Extended Two-Way Fixed Effects
#> ================================================
#> 
#> Overall ATT: 0.0345  (SE = 0.1724, p = 0.8415, 95% CI = [-0.3034, 0.3723])
#> Selected: TRUE
#> 
#> CATT (preview) [simultaneous 95% CI]:
#>  cohort   estimate        se     ci_low   ci_high      p_value selected
#>       2 -1.4250606 0.1972001 -1.8660821 -0.984039 9.912071e-13     TRUE
#>       3  0.8370976 0.2921440  0.1837421  1.490453 8.313310e-03     TRUE
#>       4  0.0000000 0.0000000  0.0000000  0.000000           NA    FALSE
#> 
#> Event Study (preview) [simultaneous 95% CI]:
#>  event_time n_cohorts   estimate        se     ci_low   ci_high      p_value
#>           0         3  0.0000000 0.0000000  0.0000000  0.000000           NA
#>           1         2  0.3597862 0.5203876 -0.8021944  1.521767 7.352670e-01
#>           2         1 -2.1375908 0.2958002 -2.7980871 -1.477095 9.912071e-13
#> 
#> Model Details:
#>   Units (N)           : 60
#>   Time periods (T)    : 4
#>   Treated cohorts (G) : 3
#>   Covariates (d)      : 2
#>   Features (p)        : 38
#>   Selected size       : 4
#>   Lambda*             : 0.0649
```

### Extract true treatment effects

To evaluate the estimate, call
[`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
on the original coefficient object. It returns both the true overall ATT
and the true cohort-specific effects. These are averages over the
population that
[`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
draws from, so they don’t depend on which units end up in your panel:

``` r

# Extract the true treatment effects
true_tes <- getTes(sim_coefs)

# Print the true overall treatment effect
cat("True Overall ATT:", true_tes$att_true, "\n")
#> True Overall ATT: -0.1111111

# Print the cohort-specific treatment effects
print(true_tes$actual_cohort_tes)
#> [1] -1.333333  1.000000  0.000000
```

From there, it’s easy to compute evaluation metrics like squared error:

``` r

squared_error <- (result$att_hat - true_tes$att_true)^2

cat("Squared error of ATT estimate:", squared_error, "\n")
#> Squared error of ATT estimate: 0.02119197
```

### Combining the workflow in one pipeline

You can also chain these steps together with the base pipe `|>`. Here we
generate coefficients, simulate a panel, and fit FETWFE in one pipeline:

``` r

coefs <- genCoefs(G = 3, T = 4, d = 2, density = 0.1, eff_size = 2, seed = 2025)

result_piped <- coefs |>
  simulateData(N = 60, sig_eps_sq = 1, sig_eps_c_sq = 1, seed = 2025) |>
  fetwfeWithSimulatedData()

cat("Estimated Overall ATT from piped workflow:", result_piped$att_hat, "\n")
#> Estimated Overall ATT from piped workflow: -0.7094745

true_tes_piped <- coefs |> getTes()

# Print the true overall treatment effect
cat("True Overall ATT:", true_tes_piped$att_true, "\n")
#> True Overall ATT: -0.6666667

# Print the squared estimation error
squared_error_piped = (result_piped$att_hat - true_tes_piped$att_true)^2

cat("Squared estimation error:", squared_error_piped, "\n")
#> Squared estimation error: 0.001832508
```

## Covariate-dependent cohort assignment

In the workflow above, cohort assignment is independent of the
covariates. Each unit is assigned to one of the $`G + 1`$ cohorts with
uniform probability $`1/(G + 1)`$, regardless of its covariate values.
That’s the simplest **data-generating process** (DGP) for cohort
assignment, but in practice cohort membership often depends on
observable traits—firm size, industry, region, and so on.

To simulate confounded assignment,
[`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
supports three options for `assignment_type` along with a scaling
parameter `assignment_strength`:

- **`assignment_type = "marginal"` (default):** uniform marginal
  assignment, independent of covariates.
- **`assignment_type = "multinomial"`:** a multinomial logit
  propensity-score model. Each unit’s cohort probability is
  ``` math
  \pi_g(x) = \frac{\exp(\gamma_g^\top x)}{\sum_{g' = 0}^{G} \exp(\gamma_{g'}^\top x)}, \quad g = 0, 1, \ldots, G,
  ```
  where $`\gamma_0 \equiv 0`$ for the never-treated reference cohort and
  each $`\gamma_g`$ is drawn from a Gaussian distribution scaled by
  `assignment_strength`.
- **`assignment_type = "ordered"`:** an ordered logit (proportional
  odds) model that uses the natural ordering of adoption times. The
  ordinal scale runs through the treated cohorts in adoption order,
  placing the never-treated cohort at the top: slot 1 is the
  earliest-adopting cohort 1, …, slot $`G`$ is the latest-adopting
  cohort $`G`$, and slot $`G + 1`$ is never-treated. Cumulative
  probabilities follow the standard McCullagh proportional-odds
  parameterization with subtraction,
  ``` math
  P(W' \le g \mid x) = \mathrm{plogis}(\alpha_g - \gamma^\top x), \quad g = 1, \ldots, G,
  ```
  using one shared $`\gamma`$ vector and cutpoints $`\alpha_g`$ chosen
  so marginal cohort probabilities are close to uniform $`1/(G + 1)`$.
  As $`\gamma^\top x`$ increases, the modal cohort moves up the scale
  from cohort 1 through cohort $`G`$ toward never-treated. Low values of
  $`\gamma^\top x`$ put more probability on early adopters, and high
  values put more probability on the never-treated group. So $`\gamma`$
  measures the propensity to be treated later (or not at all).

Section 6 of Faletto (2025) names both multinomial logit and
proportional odds as propensity-score models.

### Multinomial logit DGP

Let’s generate a panel where cohort probabilities follow a multinomial
logit model. The `assignment_strength` argument scales the logit
coefficients. When `assignment_strength = 0`, the DGP reduces to uniform
$`1/(G + 1)`$ assignment regardless of $`X`$, and larger values create
stronger dependence between covariates and cohorts:

``` r

sim_coefs_mn <- genCoefs(
  G                   = 3,
  T                   = 4,
  d                   = 2,
  density             = 0.1,
  eff_size            = 2,
  assignment_type     = "multinomial",
  assignment_strength = 1.0,
  seed                = 101
)
```

The returned `FETWFE_coefs` object stores four assignment slots
(`assignment_type`, `assignment_strength`,
`assignment_interaction_strength`, and `assignment_coefs`), along with
`fusion_structure`:

``` r

sim_coefs_mn$assignment_type
#> [1] "multinomial"
sim_coefs_mn$assignment_strength
#> [1] 1
str(sim_coefs_mn$assignment_coefs)
#> List of 6
#>  $ type                : chr "multinomial"
#>  $ strength            : num 1
#>  $ coefs               : num [1:2, 1:3] 0.181 0.785 -1.353 1.983 1.238 ...
#>  $ interactions        : NULL
#>  $ delta               : NULL
#>  $ interaction_strength: NULL
```

Here `assignment_coefs$coefs` is the $`d \times G`$ matrix of
$`\gamma_g`$ vectors, where column $`g`$ holds the propensity
coefficients for treated cohort $`g`$. Let’s simulate a panel and
inspect the resulting cohort shares:

``` r

sim_mn <- simulateData(
  sim_coefs_mn,
  N            = 200,
  sig_eps_sq   = 1,
  sig_eps_c_sq = 1,
  seed         = 101
)
cat("Empirical cohort proportions:\n")
#> Empirical cohort proportions:
print(round(sim_mn$assignments / sum(sim_mn$assignments), 3))
#> [1] 0.285 0.180 0.285 0.250
```

Fitting FETWFE works the exact same way as before:

``` r

fit_mn <- fetwfeWithSimulatedData(sim_mn, verbose = FALSE)
cat("Estimated overall ATT:", fit_mn$att_hat, "\n")
#> Estimated overall ATT: 0.207249
```

### Ordered logit DGP

The proportional-odds model uses a single shared $`\gamma`$ vector and
$`G`$ cutpoints. It makes sense when cohorts follow a natural
ordering—for example, when earlier adopters look more like later
adopters than like never-treated units. As noted above, slots 1 through
$`G`$ run from earliest to latest treated cohort, with slot $`G + 1`$ as
never-treated. Larger values of $`\gamma^\top x`$ shift units toward
later adoption or no treatment.

``` r

sim_coefs_ord <- genCoefs(
  G                   = 3,
  T                   = 4,
  d                   = 2,
  density             = 0.1,
  eff_size            = 2,
  assignment_type     = "ordered",
  assignment_strength = 1.0,
  seed                = 101
)
```

``` r

str(sim_coefs_ord$assignment_coefs)
#> List of 7
#>  $ type                : chr "ordered"
#>  $ strength            : num 1
#>  $ coefs               : num [1:2] 0.181 0.785
#>  $ cutpoints           : num [1:3] -1.2532 -0.00765 1.23988
#>  $ interactions        : NULL
#>  $ delta               : NULL
#>  $ interaction_strength: NULL
```

For the `"ordered"` DGP, `assignment_coefs$coefs` is the length-$`d`$
vector $`\gamma`$ and `assignment_coefs$cutpoints` (present only for
`"ordered"`) is the length-$`G`$ vector of cutpoints $`\alpha_g`$. The
package chooses each $`\alpha_g`$ by solving
$`E_X[\mathrm{plogis}(\alpha_g - \gamma^\top X)] = g / (G + 1)`$ via
root-finding. That ensures marginal cohort shares are close to
$`1/(G + 1)`$ for any `assignment_strength`. So `assignment_strength`
changes how strongly $`X`$ predicts $`W`$ without skewing the marginal
cohort sizes.

``` r

sim_ord <- simulateData(
  sim_coefs_ord,
  N            = 200,
  sig_eps_sq   = 1,
  sig_eps_c_sq = 1,
  seed         = 101
)
cat("Empirical cohort proportions (ordered):\n")
#> Empirical cohort proportions (ordered):
print(round(sim_ord$assignments / sum(sim_ord$assignments), 3))
#> [1] 0.315 0.220 0.250 0.215
```

### Effect of assignment strength

Here’s how the simulated cohort proportions change across three values
of `assignment_strength` under the multinomial logit DGP:

``` r

for (s in c(0.0, 1.0, 5.0)) {
  coefs_s <- genCoefs(
    G                   = 3,
    T                   = 4,
    d                   = 2,
    density             = 0.1,
    eff_size            = 2,
    assignment_type     = "multinomial",
    assignment_strength = s,
    seed                = 101
  )
  sim_s <- simulateData(
    coefs_s,
    N            = 200,
    sig_eps_sq   = 1,
    sig_eps_c_sq = 1,
    seed         = 101
  )
  cat(sprintf(
    "strength = %.1f -> proportions: %s\n",
    s,
    paste(
      round(sim_s$assignments / sum(sim_s$assignments), 3),
      collapse = ", "
    )
  ))
}
#> strength = 0.0 -> proportions: 0.32, 0.235, 0.215, 0.23
#> strength = 1.0 -> proportions: 0.285, 0.18, 0.285, 0.25
#> strength = 5.0 -> proportions: 0.3, 0.04, 0.36, 0.3
```

At `assignment_strength = 0`, the cohort shares are close to the uniform
$`1/(G + 1) = 0.25`$. As strength grows, the covariates pull the cohort
proportions away from uniform.

### Nonlinear propensity via interactions

Sometimes you want a nonlinear propensity model—for example, to
stress-test estimators that assume a linear propensity score. The
`assignment_interactions` argument adds multiplicative interaction terms
to the propensity model while leaving the outcome model on the original
covariates. Pass a list of integer pairs naming the columns of $`X`$
whose product enters the propensity:

``` r

sim_coefs_int <- genCoefs(
  G                               = 3,
  T                               = 4,
  d                               = 2,
  density                         = 0.1,
  eff_size                        = 2,
  assignment_type                 = "multinomial",
  assignment_strength             = 1.0,
  assignment_interactions         = list(c(1, 2)),
  assignment_interaction_strength = 1.0,
  seed                            = 101
)
str(sim_coefs_int$assignment_coefs$interactions)
#> List of 1
#>  $ : int [1:2] 1 2
str(sim_coefs_int$assignment_coefs$delta)
#>  num [1, 1:3] 0.896 0.254 0.55
```

Self-interactions are allowed too and add quadratic terms $`x_j^2`$:

``` r

sim_coefs_quad <- genCoefs(
  G                       = 3,
  T                       = 4,
  d                       = 2,
  density                 = 0.1,
  eff_size                = 2,
  assignment_type         = "multinomial",
  assignment_interactions = list(c(1, 1)),
  seed                    = 101
)
```

The interaction columns are built internally whenever the propensity
model is evaluated, while the simulated `pdata` retains only the
original $`d`$ covariate columns so the outcome design matrix is
unchanged. Pairs are sorted to `c(min, max)` and duplicates are removed
automatically.

### Truth derivation under non-marginal DGPs

Under the default marginal DGP, the true overall ATT is simply the
equal-weighted average of the cohort-specific effects:
``` math
\tau_\mathrm{ATT} = \frac{1}{G} \sum_{g = 1}^{G} \tau_\mathrm{ATT}(g).
```

Under covariate-dependent DGPs, that average has to use cohort-share
weights instead, matching the population weighted ATT estimand in
Section 4.2 of Faletto (2025). When
[`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
uses a non-marginal `assignment_type`,
[`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
computes this propensity-weighted aggregation automatically:

``` r

te_mn <- getTes(sim_coefs_mn)
cat("Multinomial-DGP cohort weights:\n")
#> Multinomial-DGP cohort weights:
print(round(te_mn$cohort_weights, 3))
#> [1] 0.219 0.426 0.355
cat("Propensity-weighted overall ATT:", round(te_mn$att_true, 4), "\n")
#> Propensity-weighted overall ATT: 0.1343
cat("(Uniform-weighted ATT for comparison:",
    round(mean(te_mn$actual_cohort_tes), 4), ")\n")
#> (Uniform-weighted ATT for comparison: -0.1111 )
```

The `cohort_weights` slot equals $`1/G`$ under the marginal DGP. Under
the multinomial or ordered DGPs, it equals
$`E[\pi_g(X)] / \sum_{g' \text{ treated}} E[\pi_{g'}(X)]`$, estimated by
Monte Carlo integration over the covariate distribution.

The cohort-specific effects in `actual_cohort_tes` don’t change across
assignment DGPs, because they depend only on the coefficient vector
$`\beta`$ and not on how units are assigned to cohorts.

## Targeted-sparsity coefficients for high-dimensional DGPs

The `density` argument spreads nonzero coefficients uniformly across all
coefficient coordinates. That works fine in low-dimensional designs. But
in a **high-dimensional** panel ($`p \geq NT`$) with many covariates or
few periods, the treatment-effect coordinates make up a tiny slice of
the $`p`$ entries. A random draw controlled by `density` will rarely put
nonzero signal on those treatment-effect entries, leaving the true
overall ATT at or near zero—which makes the DGP degenerate for studying
treatment-effect inference.

To avoid that,
[`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
offers a **targeted sparsity** mode through two mutually exclusive
arguments, `n_signal_cohorts` and `treat_base_levels`. Instead of
drawing nonzero entries at random, it builds the coefficient vector
deterministically by placing signal directly on a few cohorts’ fused
base levels and setting every other coordinate to zero. That guarantees
a sparse, heterogeneous truth with positive cohort-weight
(propensity-score) variance $`V_2 > 0`$. With `n_signal_cohorts`, the
true overall ATT is also guaranteed to be nonzero (a hand-specified
`treat_base_levels` vector with mixed signs could still cancel to zero).

`n_signal_cohorts = k` is the quick option. Cohort 1 gets a base level
of 0, and cohorts `2..(k + 1)` get the fused base levels
`eff_size * (1, 2, ..., k)`, giving `k` nonzero coordinates:

``` r

# A high-dimensional design (d = 12 covariates) with a controlled, sparse,
# heterogeneous truth -- signal on 2 cohorts' fused base levels:
hd_coefs <- genCoefs(
  G = 3, T = 5, d = 12,
  density = 0.2, # ignored in targeted-sparsity mode, but still required
  eff_size = 2,
  n_signal_cohorts = 2,
  seed = 2
)
te <- getTes(hd_coefs)
# A guaranteed non-zero, heterogeneous truth (which a density-based draw at this
# dimension almost never produces):
c(overall_ATT = te$att_true)
#> overall_ATT 
#>    2.666667
te$actual_cohort_tes # per-cohort: baseline 0, then two distinct effects
#> [1] 0 2 6
```

If you want full control, pass `treat_base_levels` as a length-`G`
vector of fused base levels for each cohort. Keep in mind that you’re
passing fused base levels instead of the per-cohort ATTs directly. Under
`fusion_structure = "cohort"`, a vector `(b_1, ..., b_G)` produces
cumulative cohort ATTs `cumsum(b)`. For example, `c(0, m, 0)` yields
cohort ATTs `(0, m, m)`. See
[`?genCoefs`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
for all options.
