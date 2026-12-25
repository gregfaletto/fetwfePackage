# Choosing a fusion structure: cohort vs. event-study penalties

``` r

library(fetwfe)
```

## What a “fusion structure” is

FETWFE estimates a separate treatment effect $`\tau_{g, t}`$ for every
treated cohort $`g`$ in every post-treatment period $`t`$, and shrinks
those effects toward each other with a **fusion penalty**. Instead of
penalizing each coefficient on its own, a fusion penalty acts on
differences between selected pairs of treatment effects. Pushing a
difference toward zero pools the two effects together, allowing the
estimator to borrow strength across cells. The choice of which pairs get
differenced is the **fusion structure**, and it reflects the kind of
similarity you expect across treatment effects.

In
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
you pick a fusion structure with the `fusion_structure` argument:

``` r

fetwfe(..., fusion_structure = "cohort")       # the default
fetwfe(..., fusion_structure = "event_study")  # fuse across cohorts at each event time
```

Both penalties are soft, data-driven shrinkage rules. The estimator
pools toward the chosen structure, yet it can depart from that structure
whenever the data show real heterogeneity. So your choice of fusion
structure does **not** affect the asymptotic validity of the estimator.
Lemma F.1 of Faletto (2025) proves that the default penalty matrix has
$`\sigma_{\max} \le 3`$ and $`\sigma_{\min} \geq 1 / (T \sqrt{2T})`$.
The event-study penalty satisfies the tighter upper bound
$`\sigma_{\max} \le \sqrt{6} \le 3`$ with the same lower bound (both
proved in a revision of Faletto (2025) in preparation), so every
consistency, restriction-selection, and inference result in Faletto
(2025) holds for both. Picking the less well-matched structure can hurt
efficiency by making estimates noisier, while leaving consistency and
confidence interval coverage intact.

### `fusion_structure = "cohort"` (the default)

The default penalty applies a direct penalty $`|\tau_{g_1, g_1}|^q`$ to
the earliest cohort’s initial effect and fuses two kinds of differences.
First, it fuses each later cohort’s initial (event-time 0) treatment
effect to the preceding cohort’s initial effect, penalizing
$`|\tau_{g_k, g_k} - \tau_{g_{k-1}, g_{k-1}}|^q`$ for
$`k = 2, \ldots, G`$. Second, it fuses adjacent post-treatment periods
within each cohort, penalizing $`|\tau_{g_k, t} - \tau_{g_k, t-1}|^q`$
for $`t \geq g_k + 1`$. (It does **not** fuse adjacent cohorts at the
same calendar period.) When covariates are present ($`d > 0`$), the same
penalty structure applies to each covariate-by-treatment interaction
block. This is an agnostic default that smooths initial effects across
neighboring cohorts and smooths post-treatment paths within each cohort,
without privileging an event-time summary.

### `fusion_structure = "event_study"`

The event-study penalty fuses effects at the same **event time**
$`e = t - g \in \{0, 1, 2, \ldots\}`$ (time since treatment) across
cohorts. For each later cohort $`g_k`$ ($`k \geq 2`$) and each event
time $`e = 0, \ldots, T - g_k`$, it penalizes the difference
$`|\tau_{g_k, g_k + e} - \tau_{g_{k-1}, g_{k-1} + e}|^q`$ against the
preceding cohort. Along the earliest cohort $`g_1`$, it includes a
within-cohort spine (penalizing $`\tau_{g_1, g_1}`$ and its
adjacent-period differences) so the transformation matrix is invertible.
As with the default penalty, the same structure applies to each
covariate-by-treatment interaction block when $`d > 0`$.

This penalty pools toward the restriction that treatment effects depend
only on time since treatment, matching the standard dynamic aggregation
used across applied difference-in-differences (for example,
`did::aggte(type = "dynamic")`). When treatment effects are driven
mainly by exposure length, such as a gradual onset or a dose response
that builds over time, pooling across cohorts at each event time lets
you estimate the dynamic path more efficiently.

## Two meanings of “event study”

The phrase “event study” shows up in `fetwfe` in two distinct places,
and mixing them up is easy to do:

- **`fusion_structure = "event_study"`** is a penalty applied during
  estimation. It changes the **fit**—the coefficient estimates
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  returns.
- **`eventStudy(fit)`** and
  **`simultaneousCIs(fit, family = "event_study")`** are reporting
  summaries applied after fitting. `eventStudy(fit)` aggregates an
  existing fit to one effect per event time (it takes no `family`
  argument, and under the default `ci_type = "simultaneous"` its
  `ci_low` and `ci_high` columns already carry the simultaneous band).
  `simultaneousCIs(fit, family = "event_study")` returns the full
  simultaneous-CI object with its critical value and optional bootstrap
  mode. Neither alters the underlying fit.

These two choices are independent. You can compute an event-time summary
of a fit from the default cohort penalty, or a cohort summary of a fit
from the event-study penalty:

``` r

# event-time SUMMARY of a default (cohort-penalized) fit:
eventStudy(fetwfe(..., fusion_structure = "cohort"))

# cohort SUMMARY of an event-study-penalized fit:
simultaneousCIs(fetwfe(..., fusion_structure = "event_study"), family = "cohort")
```

In the demo below, we’ll call
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
on fits from both penalties to illustrate that separation directly.

## A side-by-side demo

Let’s simulate a panel whose true treatment effects are sparse in the
event-study basis. That means effects sharing the same event time $`e`$
are mostly fused across cohorts. As a result, the true effect depends
mainly on time since treatment. We can generate this truth directly with
`genCoefs(fusion_structure = "event_study")`, fit the simulated panel
with both fusion structures, and compare how well each recovers the true
effects.

We’ll use the package’s simulation tools
([`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md),
[`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md),
and
[`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md)).
See
[`vignette("simulation_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/simulation_vignette.md)
for a full guide. The treatment effects occupy a known block of the
coefficient vector, and
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
returns their indices in `treat_inds` (see
[`?fetwfe`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).

``` r

G <- 6L
T <- 9L
d <- 1L
N <- 400L

# Generate truth that is sparse in the event-study basis directly, with
# fusion_structure = "event_study", at seed 23 (see the note after the plot);
# density 0.25 keeps the truth genuinely sparse in the event-study basis.
coefs <- genCoefs(
  G = G, T = T, d = d, density = 0.25, eff_size = 2, seed = 23,
  fusion_structure = "event_study"
)

# Locate the treatment-effect block tau_{g, t} (cohort-major order).
cohort_times <- getTes(coefs)$cohort_times # each cohort's first treated period
n_k <- T - cohort_times + 1 # number of post-treatment effects per cohort
num_treats <- sum(n_k)
base_cols <- G + (T - 1) + d + d * G + d * (T - 1) # fixed effects + covariate terms
# `fetwfe()` reports these positions as an integer vector, so build `treat_inds`
# as an integer too (the `base_cols` arithmetic above is double-typed) -- this
# keeps the `identical()` cross-check below exact rather than tripping on storage
# mode.
treat_inds <- as.integer(base_cols + seq_len(num_treats)) # the tau block

# Event time (time since treatment) of each tau, in the same order.
event_time <- unlist(lapply(n_k, function(nk) 0:(nk - 1)))

# The true per-cell treatment effects, generated natively (not hand-built).
true_te <- coefs$beta[treat_inds]

sim <- simulateData(coefs, N = N, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 23)
```

Now let’s fit the same simulated panel under each fusion structure:

``` r

# Use 3-fold CV here to keep the vignette build fast (the default is 10).
fit_cohort <- fetwfeWithSimulatedData(sim, cv_folds = 3)
fit_event <- fetwfeWithSimulatedData(
  sim,
  fusion_structure = "event_study",
  cv_folds = 3
)

# The positions we wrote the truth to are exactly the ones fetwfe() reports as
# the treatment effects, so we can compare estimates to the truth cell by cell.
stopifnot(identical(treat_inds, fit_cohort$treat_inds))
```

How well does each fit recover the true effects across all 33 cells?
Let’s compute the mean squared error against the known truth:

``` r

mse <- function(fit) mean((fit$beta_hat[treat_inds] - true_te)^2)
errs <- c(cohort = mse(fit_cohort), event_study = mse(fit_event))
round(errs, 3)
#>      cohort event_study 
#>       0.141       0.071
```

On this draw, the event-study penalty cuts cell-level recovery error by
about 49%. Because the true effects follow an event-study pattern,
pooling cohorts at each event time aligns with the truth. The default
penalty instead fuses initial effects across cohorts and smooths within
each cohort over time. It doesn’t pool later event times across cohorts
directly.

We can also inspect the reporting-level summary. Below we aggregate both
fits to one effect per event time with
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
and overlay the true profile:

``` r

library(ggplot2)
library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union

profiles <- dplyr::bind_rows(
  as.data.frame(eventStudy(fit_cohort)) |>
    dplyr::mutate(structure = "cohort (default)"),
  as.data.frame(eventStudy(fit_event)) |>
    dplyr::mutate(structure = "event_study")
)
# True profile per event time: the mean of the natively generated tau at each
# event time (the truth is event-study-sparse, not a clean formula line).
truth <- aggregate(
  estimate ~ event_time,
  data = data.frame(event_time = event_time, estimate = true_te),
  FUN = mean
)

ggplot(profiles, aes(event_time, estimate, color = structure, fill = structure)) +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.6) +
  geom_line(
    data = truth, aes(event_time, estimate),
    color = "black", linetype = "dashed", inherit.aes = FALSE
  ) +
  labs(
    title = "Recovering an event-time treatment-effect profile",
    subtitle = "dashed black = true event-time profile (mean generated tau by event time)",
    x = "event time (periods since treatment)",
    y = "treatment effect",
    color = "fusion_structure", fill = "fusion_structure"
  ) +
  theme_minimal()
```

![](fusion_structure_vignette_files/figure-html/unnamed-chunk-8-1.png)

The profile from the event-study fit tracks the dashed truth more
closely. The default fit lags behind because its within-cohort smoothing
pulls later effects toward earlier periods within the same cohort
instead of pooling across cohorts at the same event time.

(Keep in mind that on any single simulated draw, the size and
occasionally even the direction of this gap can vary. Across draws from
this event-study-sparse DGP, the event-study penalty beats the default
on roughly four out of five seeds, and the cell-level MSE above captures
that advantage more reliably than the aggregated profile. Seed 23 is a
median draw for that reduction in cell-level MSE, though the visual gap
between the two curves is wider here than on most draws.)

## When to prefer each

- **Prefer `fusion_structure = "event_study"`** when you expect
  treatment effects to depend mainly on **time since treatment** (such
  as a gradual onset, or an effect that builds up or decays with
  exposure) and you want to pool strength across cohorts at each event
  time. This matches the standard event-study assumption in applied DiD.
  Shrinking toward an event-study pattern is easy to explain to your
  audience.
- **Prefer `fusion_structure = "cohort"` (the default)** when treatment
  effects may differ across cohorts and evolve smoothly over time within
  each cohort. It fuses initial effects across neighboring cohorts and
  fuses adjacent post-treatment periods within each cohort, making it a
  safe agnostic starting point when you don’t have a strong prior that
  event time drives everything.

Both penalties are data-driven and have the same asymptotic guarantees
from Faletto (2025). This choice is about efficiency. If you aren’t
sure, start with the default. Switch to `"event_study"` when the dynamic
path over time since treatment is your main focus and you expect cohorts
to share it.

## Supplying your own fusion matrix `D_N` (advanced)

Both built-in options are special cases of a more general setup. Under
the hood,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
applies a **forward-differences matrix** `D_N` to the treatment-effect
block, penalizes the transformed coordinates, and maps the estimates
back with `solve(D_N)`. You can pass your own `num_treats x num_treats`
matrix via `fusion_matrix` to encode a custom restriction structure—for
example, fusing cohorts that share an industry. When supplied,
`fusion_matrix` overrides `fusion_structure` for the base
treatment-effect block and, when `d > 0`, for all `d`
covariate-by-treatment interaction blocks as well (the fixed-effect
blocks are unchanged).

### The row/column ordering

Because `D_N` is indexed by position, its rows and columns must match
the **cohort-major `(g, t)` order** that
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
uses for treatment effects. Row and column `i` correspond to base
treatment effect `i`:

- Cohorts appear in adoption order, and each cohort’s effects run in
  post-treatment period order ($`\tau_{g, g}, \tau_{g, g + 1}, \ldots`$,
  corresponding to event times $`e = 0, 1, \ldots`$).
- A cohort first treated at position `k` among the `T` sorted periods
  has `T - k + 1` effects, and `num_treats` is their sum across treated
  cohorts. The periods and cohorts are those in the panel
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  actually fits (see the `treatment` and `allow_no_never_treated`
  arguments in
  [`?fetwfe`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).
  Because the simulator codes time as `1, ..., T`, the total here is
  `sum(n_k)` using the `n_k` computed above. When cohorts adopt in
  consecutive periods `2, ..., G + 1`, this equals
  `T * G - G * (G + 1) / 2`.
- Treated cohort `j` (in adoption order) occupies rows
  `first_inds[j]:(first_inds[j + 1] - 1)` (with the last cohort running
  through `num_treats`), where
  `first_inds <- cumsum(c(1, head(n_k, -1)))`.
- `fit$treat_inds` gives the positions of these effects inside
  `beta_hat`. Its length, `length(fit$treat_inds)`, equals `num_treats`.

In forward-difference form, `theta = D_N %*% beta` is the penalized
(sparse) vector and `beta = solve(D_N) %*% theta` maps back to the
original scale. You pass `D_N`, and
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
computes `solve(D_N)` internally.

### Worked example

Let’s reuse the `sim` panel and `n_k` vector from the demo above, build
`first_inds` explicitly, and pass a custom `D_N` to
[`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md):

``` r

# first_inds in the same cohort-major order the matrix must follow: cohort 1
# starts at row 1, and each later cohort starts after the previous cohort's
# block (of size n_k).
first_inds <- cumsum(c(1, head(n_k, -1)))
first_inds # the 1-based starting row of each cohort's first effect
#> [1]  1  9 16 22 27 31

# A within-cohort backward-differences D_N: penalize each cohort's first effect
# directly (toward zero) and every later effect toward its within-cohort
# predecessor. (theta_i = beta_i - beta_{i-1} within a cohort; theta = beta at
# each cohort's first effect.) This is one transparent, hand-built example; any
# invertible num_treats x num_treats matrix in this row order is accepted.
D_N <- diag(num_treats)
for (k in seq_along(first_inds)) {
  start <- first_inds[k]
  end <- if (k < length(first_inds)) first_inds[k + 1] - 1 else num_treats
  if (end > start) {
    for (i in (start + 1):end) {
      D_N[i, i - 1] <- -1
    }
  }
}

fit_custom <- fetwfeWithSimulatedData(
  sim,
  fusion_matrix = D_N,
  cv_folds = 3
)

# A finite, well-formed fit; the custom block was used throughout.
fit_custom$att_hat
#> [1] -1.31716
```

You can build any custom `D_N` the same way. Decide which differences
you want to penalize, assemble the forward-differences matrix in
cohort-major order, and pass it as `fusion_matrix`.

### Staying inside the theoretical guarantees

Under the fixed-dimension asymptotic theory of Faletto (2025), valid
standard errors and confidence intervals hold for **any** finite,
invertible `D_N`, because the theory depends on `D_N` only through
invertibility and the bounds on its singular values, and any fixed
invertible matrix has singular values in a fixed positive range.
Swapping one valid `D_N` for another changes only constant factors in
the proofs. You don’t need to tune `D_N` to hit particular
singular-value targets—finite and invertible is enough.

[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
enforces only that requirement. It stops with an error if
`fusion_matrix` isn’t a finite, invertible numeric matrix of dimension
`num_treats x num_treats`. If `D_N` is invertible but near-singular,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
emits a [`warning()`](https://rdrr.io/r/base/warning.html) and proceeds
with estimation. A near-singular matrix can make `solve(D_N)`
numerically unstable, so that warning is a signal to pick a
better-conditioned `D_N` if you can.

``` r

# A near-singular (but invertible) D_N: estimation proceeds, with a heads-up.
near_singular <- diag(num_treats)
near_singular[1, 1] <- 1e-12
fit_warned <- tryCatch(
  fetwfeWithSimulatedData(sim, fusion_matrix = near_singular),
  warning = function(w) conditionMessage(w)
)
# The warning message (estimation still succeeds if you allow the warning):
cat(fit_warned)
#> fusion_matrix is numerically near-singular (reciprocal condition number = 1e-12 < 1e-10). It is still invertible and yields a valid point estimator, but solve(fusion_matrix) may be numerically unreliable; consider a better-conditioned D_N.
```

## References

- Faletto, G. (2025). *Fused Extended Two-Way Fixed Effects for
  Difference-in-Differences With Staggered Adoptions.* arXiv preprint.
  <https://arxiv.org/abs/2312.05985>
- Callaway, B., & Sant’Anna, P. H. C. (2021). Difference-in-Differences
  with multiple time periods. *Journal of Econometrics*, 225(2),
  200–230. <https://doi.org/10.1016/j.jeconom.2020.12.001>
