
<!-- README.md is generated from README.Rmd. Please edit that file and re-knit with devtools::build_readme(). -->

# Fused Extended Two-Way Fixed Effects

<!-- badges: start -->

[![R-CMD-check](https://github.com/gregfaletto/fetwfePackage/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/gregfaletto/fetwfePackage/actions/workflows/R-CMD-check.yaml)
[![CRAN
status](https://www.r-pkg.org/badges/version/fetwfe)](https://CRAN.R-project.org/package=fetwfe)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/grand-total/fetwfe)](https://CRAN.R-project.org/package=fetwfe)
[![Lifecycle:
stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
<!-- badges: end -->

The `{fetwfe}` package implements **fused extended two-way fixed
effects** (FETWFE), a method for estimating treatment effects in
difference-in-differences with staggered adoptions.

When units adopt treatment at different times, treatment effects usually
vary across adoption cohorts and over time since treatment. The
conventional two-way fixed effects (TWFE) estimator is biased under this
kind of heterogeneity, because it effectively uses units that were
already treated as controls for newly treated ones, contaminating the
estimate.

FETWFE starts from a fully heterogeneous model with a separate effect
for every cohort and time period, and adds a **fusion penalty** that
shrinks together similar effects across neighboring cohorts and periods.
That lets the data decide which effects to pool and which to keep
separate. And unlike ad hoc model selection, FETWFE still gives you
**asymptotically valid standard errors and confidence intervals** for
the resulting estimates.

- For a brief introduction to the methodology, as well as background on
  difference-in-differences with staggered adoptions and motivation for
  FETWFE, see this [blog
  post](https://gregoryfaletto.com/2023/12/13/new-paper-fused-extended-two-way-fixed-effects-for-difference-in-differences-with-staggered-adoptions/).
- For more detailed slides on the methodology (but less detailed than
  the paper), see
  [here](https://gregoryfaletto.com/2024/02/11/presentation-on-fused-extended-two-way-fixed-effects/).
- Check out the most recent draft of the full paper
  [here](https://arxiv.org/abs/2312.05985).
- This [blog
  post](https://gregoryfaletto.com/2025/01/03/new-r-fetwfe-package-implementing-fused-extended-two-way-fixed-effects/)
  explains a little more about what the package does under the hood, if
  you’re interested.

## Installation

To install the released version of `{fetwfe}` from CRAN:

``` r
install.packages("fetwfe")
```

Or the latest development version from GitHub:

``` r
# install.packages("remotes")  # if needed
remotes::install_github("gregfaletto/fetwfePackage")
```

## A worked example: fit, extract, plot

The main function is `fetwfe()`. Let’s run it on the `divorce` dataset
from the `bacondecomp` package, which tracks unilateral “no-fault”
divorce laws and female suicide rates across US states. This uses the
data from the empirical application of Stevenson and Wolfers (2006) in
Section 8 of Faletto (2025):

``` r
library(fetwfe)
library(bacondecomp)

data(divorce)
# Female subset; `changed` is the absorbing 0/1 divorce-reform indicator, and the
# response is the elasticity-scaled female suicide rate. Noise variances are
# supplied (precomputed by REML) to keep the call fast.
divorce_f <- divorce[divorce$sex == 2, ]

res <- fetwfe(
    pdata = divorce_f,
    time_var = "year",
    unit_var = "st",
    treatment = "changed",
    covs = c("murderrate", "lnpersinc", "afdcrolls"),
    response = "suiciderate_elast_jag",
    sig_eps_sq = 0.0344,
    sig_eps_c_sq = 0.1507,
    q = 0.5
)
```

(If you run this interactively, you’ll see two expected preprocessing
warnings. `fetwfe()` drops the 9 states already treated in 1964 and
drops `murderrate`, which is missing for NY in 1964.)

First, let’s pull out the overall average treatment effect on the
treated (ATT) and its 95% Wald confidence interval:

``` r
round(c(
    ATT = res$att_hat,
    SE = res$att_se,
    CI_low = res$att_hat - qnorm(0.975) * res$att_se,
    CI_high = res$att_hat + qnorm(0.975) * res$att_se
), 4)
#>     ATT      SE  CI_low CI_high 
#> -0.0432  0.0239 -0.0902  0.0037
```

(Calling `summary(res)` prints the full report, including the overall
ATT, per-cohort and event-study effects, and model details.)

Since the overall ATT is an average, you’ll usually want to see the
heterogeneity underneath. `cohortStudy()` and `eventStudy()` return tidy
data frames covering every adoption cohort or time since treatment,
including cohorts that FETWFE fused to zero (`selected = FALSE`):

``` r
cohortStudy(res)
#>    cohort    estimate         se       ci_low    ci_high    p_value selected
#> 1    1969  0.00000000 0.00000000  0.000000000 0.00000000         NA    FALSE
#> 2    1970 -0.40204880 0.29581815 -1.161993141 0.35789554 0.61559558     TRUE
#> 3    1971  0.00000000 0.00000000  0.000000000 0.00000000         NA    FALSE
#> 4    1972  0.00000000 0.00000000  0.000000000 0.00000000         NA    FALSE
#> 5    1973 -0.04892446 0.02283780 -0.107593810 0.00974490 0.15079829     TRUE
#> 6    1974  0.00000000 0.00000000  0.000000000 0.00000000         NA    FALSE
#> 7    1975  0.00000000 0.00000000  0.000000000 0.00000000         NA    FALSE
#> 8    1976 -0.09061206 0.04413842 -0.204001785 0.02277767 0.18491866     TRUE
#> 9    1977 -0.10164620 0.06382665 -0.265614154 0.06232176 0.44540959     TRUE
#> 10   1980  0.00000000 0.00000000  0.000000000 0.00000000         NA    FALSE
#> 11   1984  0.00000000 0.00000000  0.000000000 0.00000000         NA    FALSE
#> 12   1985  0.13795002 0.05087020  0.007266626 0.26863341 0.03300939     TRUE
```

(The selected 1976 and 1985 cohorts are single states. One state can’t
show how much the covariates vary within its cohort, so their standard
errors don’t count that variation and are too small if the effect varies
with the covariates; `print(res)` and `summary(res)` name such cohorts
in a note.)

You can plot the event-study estimates and their confidence intervals
directly with `plot()`, or pass `type = "catt"` for the per-cohort
average effects:

``` r
plot(res, type = "event_study")
```

<img src="man/figures/README-event-study-plot-1.png" alt="Event-study plot: estimated effect of no-fault divorce reform on the elasticity-scaled female suicide rate, by years since adoption, with confidence intervals." width="100%" />

For the full set of vignettes and function documentation, see the
[package website](https://gregfaletto.github.io/fetwfePackage/) and the
[CRAN page](https://CRAN.R-project.org/package=fetwfe).

## Penalty and fusion structures

You can choose the geometry of the fusion penalty through the
`fusion_structure` argument of `fetwfe()`:

- **`"cohort"`** is the default. It fuses treatment effects within and
  between cohorts—the two-way fusion structure in Faletto (2025).
- **`"event_study"`** fuses effects across cohorts at the same time
  since treatment (event time `e = t - g`).

If you want a custom penalty beyond those two options, pass any
invertible `num_treats x num_treats` differencing matrix `D_N` to
`fusion_matrix`. You can also set `fusion_structure` in `genCoefs()` for
simulation studies.

For guidance on which option to pick, see
`vignette("fusion_structure_vignette", package = "fetwfe")`.

## References

- Faletto, G. (2025). *Fused Extended Two-Way Fixed Effects for
  Difference-in-Differences with Staggered Adoptions*. [arXiv preprint
  arXiv:2312.05985](https://arxiv.org/abs/2312.05985).
- Stevenson, B., & Wolfers, J. (2006). Bargaining in the Shadow of the
  Law: Divorce Laws and Family Distress. *The Quarterly Journal of
  Economics*, 121(1), 267-288.
