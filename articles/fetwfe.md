# fetwfe: A Package for Fused Extended Two-Way Fixed Effects

## Introduction

If you understand the basic idea of what difference-in-differences with
staggered adoptions is, all you need to know about fused extended
two-way fixed effects (FETWFE) to get started using the
[fetwfe](https://gregfaletto.github.io/fetwfePackage/) package is this:
given an appropriately formatted panel data set,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
will give you an estimate of the overall average treatment effect on the
treated units, the average treatment effect within each cohort, and
standard errors for each of these estimates.

Feel free to skip to the “Package Usage” section if you want to jump
right in to using the package. In the next “Background” subsection, you
can read a little more background information on the methodology if
you’d like.

### Background

This vignette is written under the assumption that you’re at least
vaguely familiar with developments in
[difference-in-differences](https://en.wikipedia.org/wiki/Difference_in_differences)
with [staggered
adoptions](https://mike-data-analysis.share.connect.posit.cloud/sec-difference-in-differences.html#sec-multiple-periods-and-variation-in-treatment-timing)
since about 2018. Just to make sure we’re on the same page, the brief
recap is:

- Historically, under staggered adoptions researchers used the [standard
  two-way fixed effects
  estimator](https://mike-data-analysis.share.connect.posit.cloud/sec-difference-in-differences.html#sec-two-way-fixed-effects)
  and interpreted the coefficient on the treatment dummy as an average
  treatment effect on the treated units.
- In the late 2010s, econometricians formally checked what this
  estimator was doing and found that in fact, this coefficient was not
  any kind of reasonable average treatment effect estimator.
- Since then, a number of new difference-in-differences estimators that
  are asymptotically unbiased under staggered adoptions have been
  developed.

The estimator in this package, fused extended two-way fixed effects
(FETWFE), is one of those asymptotically unbiased estimators. Of course,
I made this estimator because I think FETWFE brings something to the
table that the others don’t. Here’s a brief summary on that:

One issue with these estimators has been that they’ve worked so hard to
be unbiased that they are **inefficient** (in the language of
econometrics), or **high-variance** (in the language of machine
learning). These estimators add extra parameters in order to remove
bias, but estimating extra parameters means you have less data per
parameter and your estimates are noisier.

In machine learning, creating a more flexible estimator with lots of
parameters and then finding that it is too high variance (that is, it
*overfits*) is a familiar issue. The most common solution has been
regularization.

You could just add $`\ell_2`$ or $`\ell_1`$ regularization to a
difference-in-differences regression estimator and probably see an
improvement in your efficiency, but FETWFE does something more
sophisticated than that. (Plus, that approach wouldn’t allow you to get
valid standard errors for your treatment effect estimates, but FETWFE
does.) Qualitatively, FETWFE uses machine learning to learn which of
these added parameters were actually unnecessary to add, and then takes
them back out in order to improve efficiency.

That’s all the description I’ll give you in this vignette. You can learn
all of the details in the paper on arXiv:

> **[Fused Extended Two-Way Fixed Effects for Difference-in-Differences
> With Staggered Adoptions](https://arxiv.org/abs/2312.05985)**

If you want to learn a little more before you dive into the full paper,
here are some other resources with descriptions of the methodology that
provide a little more detail than this vignette:

- My [blog
  post](https://gregoryfaletto.com/2023/12/13/new-paper-fused-extended-two-way-fixed-effects-for-difference-in-differences-with-staggered-adoptions/)
  announcing the paper.
- [Some
  slides](https://gregoryfaletto.com/2024/02/11/presentation-on-fused-extended-two-way-fixed-effects/)
  I made for a presentation on FETWFE.
- Another [blog
  post](https://gregoryfaletto.com/2025/01/03/new-r-fetwfe-package-implementing-fused-extended-two-way-fixed-effects/)
  focused on what this package is doing under the hood.

But the headline summary of what fused extended two-way fixed effects
brings to the table in a crowded field of estimators is: **fused
extended two-way fixed effects is not only unbiased, it also uses
machine learning to maximize efficiency (minimize variance)**. Further,
unlike many machine learning estimators, **fused extended two-way fixed
effects gives you valid standard errors for the treatment effect
estimates.**

## Package Usage

The package’s main function is
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
which implements the FETWFE estimator. Its primary arguments include:

- **`pdata`**: A data frame in panel (long) format.
- **`time_var`**: A character string specifying the name of the time
  period variable.
- **`unit_var`**: A character string specifying the unit (like state or
  firm) variable.
- **`treatment`**: A character string specifying the treatment indicator
  variable (which must be an absorbing binary indicator).
- **`response`**: A character string specifying the response (outcome)
  variable.
- **`covs`**: A character vector of covariate names or a one-sided
  formula (like `~ x1 + x2`), if applicable. After units treated in
  period 1 are dropped,
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  evaluates each covariate at the remaining units’ period-1 values and
  ignores later periods. Any covariate that is missing or constant in
  period 1 across those units is dropped with a warning, and the fit
  stops with an error if a remaining covariate is infinite in period 1
  for any retained unit. Factor covariates drop unused levels and use
  the first remaining level as baseline, which affects
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and rank-deficient `etwfe(add_ridge = TRUE)` estimates (see
  [`?fetwfe`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).
- **`add_ridge`**: If `TRUE`, adds a small ridge ($`\ell_2`$) penalty on
  the untransformed coefficients. The default is `FALSE`, and this
  option implements the extension for settings where $`p`$ is comparable
  to $`N`$ in Faletto (2025, “Incorporating Direct Ridge Regularization
  into FETWFE”). You don’t need it for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  or
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  when the design is rank-deficient, because their bridge penalty
  already handles that. On the unpenalized
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  setting `add_ridge = TRUE` lets a rank-deficient design return point
  estimates without standard errors instead of stopping—for example,
  when covariates are collinear or, for
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  when a cohort has fewer than `d + 1` units.
- **Additional tuning parameters:** Options such as the bridge penalty
  exponent `q`, the fusion penalty geometry (`fusion_structure`, which
  defaults to `"cohort"` and also supports `"event_study"`, or a custom
  `fusion_matrix`), verbosity, and standard error calculation.

The function returns a list containing, for example, the estimated
overall average treatment effect, cohort-specific treatment effects,
standard errors (when available), and various diagnostic quantities.

You can get the full documentation details by using
[`?fetwfe`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
in R when you have the package loaded.

In practice, working with a fit comes down to three steps:

1.  **Fit:** call
    [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
    on your panel.
2.  **Extract:** pull out the treatment effects at the granularity you
    want with
    [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
    for adoption cohorts,
    [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
    for time since treatment, or
    [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
    for individual cohort-by-time cells. The overall ATT is on the fit
    as `att_hat` and `att_se`.
3.  **Plot:** visualize the estimates with
    `plot(fit, type = "event_study")` or `plot(fit, type = "catt")`.

For details on how the package computes standard errors, the assumptions
behind them, and an experimental cluster-robust sensitivity check
(`se_type = "cluster"`), see
[`vignette("inference_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md).
For family-wise simultaneous confidence bands
([`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md))
and the zero-effect test based on selection consistency, see
[`vignette("simultaneous_cis_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/simultaneous_cis_vignette.md).

In the next sections, we’ll walk through examples of how
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
is used.

### Simulated Data Example

I’ll start illustrating how to use
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
by using a simulated data set. The example below simulates a balanced
panel with 20 time periods and 30 individuals. Each individual is
assigned at random to one of five cohort levels; with the randomly drawn
treatment timing, three of those levels resolve to cohorts that are
actually treated within the panel window and the rest are never treated.

In the simulation, each individual is assigned a random cohort (which
determines the timing of treatment) and three time-invariant covariates
are generated. The response variable is constructed so that, after
treatment, its evolution depends on a treatment effect (which varies by
cohort) and a linear trend, plus the covariates and some random noise.

Below is the complete code for simulating the data, converting it into
the required pdata format, and running the
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
function.

**I borrowed some of the below code from [Asjad
Naqvi](https://asjadnaqvi.github.io/)’s helpful [website for DiD
estimators](https://asjadnaqvi.github.io/DiD/docs/code_r/). Thanks for
sharing the code publicly!**

``` r

# Set seed for reproducibility
set.seed(123456L)

# 20 time periods, 30 individuals, and 5 cohort levels
tmax = 20; imax = 30; nlvls = 5

dat =
  expand.grid(time = 1:tmax, id = 1:imax) |>
  within({
    cohort      = NA
    effect      = NA
    first_treat = NA
    cov1        = NA
    cov2        = NA
    cov3        = NA
    for (chrt in 1:imax) {
      cohort = ifelse(id==chrt, sample.int(nlvls, 1), cohort)
    }
    for (lvls in 1:nlvls) {
      effect      = ifelse(cohort==lvls, sample(2:10, 1), effect)
      first_treat = ifelse(cohort==lvls, sample(1:(tmax+6), 1), first_treat)
    }
    # three time-invariant covariates: one value per individual,
    # drawn AFTER the timing loop so first_treat is unchanged
    for (chrt in 1:imax) {
      cov1 = ifelse(id==chrt, rnorm(1), cov1)
      cov2 = ifelse(id==chrt, rnorm(1), cov2)
      cov3 = ifelse(id==chrt, rnorm(1), cov3)
    }
    first_treat = ifelse(first_treat>tmax, Inf, first_treat)
    treat       = time >= first_treat
    rel_time    = time - first_treat
    y           = id + time + ifelse(treat, effect*rel_time, 0) +
                  0.5*cov1 - 0.7*cov2 + 1.2*cov3 + rnorm(imax*tmax)
    rm(chrt, lvls, cohort, effect)
  })

head(dat)
```

    ##   time id         y rel_time treat       cov3      cov2       cov1 first_treat
    ## 1    1  1 1.3403587     -Inf FALSE -0.5019485 0.1582893 -0.8962503         Inf
    ## 2    2  1 0.2842639     -Inf FALSE -0.5019485 0.1582893 -0.8962503         Inf
    ## 3    3  1 3.7222320     -Inf FALSE -0.5019485 0.1582893 -0.8962503         Inf
    ## 4    4  1 3.6309664     -Inf FALSE -0.5019485 0.1582893 -0.8962503         Inf
    ## 5    5  1 6.6701082     -Inf FALSE -0.5019485 0.1582893 -0.8962503         Inf
    ## 6    6  1 6.0159986     -Inf FALSE -0.5019485 0.1582893 -0.8962503         Inf

The simulated data (`dat`) now has columns for time, id, a treatment
indicator (`treat`), three time-invariant covariates (`cov1`, `cov2`,
`cov3`), and a response variable (`y`). Next, we convert this data into
the panel data format required by
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md).

``` r

library(dplyr)

# Specify column names for the pdata format
time_var <- "time"       # Column for the time period
unit_var <- "unit"       # Column for the unit identifier
treatment <- "treated"   # Column for the treatment dummy indicator
response <- "response"   # Column for the response variable

# Convert the dataset
pdata <- dat |>
  mutate(
    # Rename id to unit and convert to character
    {{ unit_var }} := as.character(id),
    # Ensure treatment dummy is 0/1
    {{ treatment }} := as.integer(treat),
    # Rename y to response
    {{ response }} := y
  ) |>
  select(
    {{ time_var }}, {{ unit_var }}, {{ treatment }}, {{ response }},
    cov1, cov2, cov3
  )

# Preview the resulting pdata dataframe
head(pdata)
```

    ##   time unit treated  response       cov1      cov2       cov3
    ## 1    1    1       0 1.3403587 -0.8962503 0.1582893 -0.5019485
    ## 2    2    1       0 0.2842639 -0.8962503 0.1582893 -0.5019485
    ## 3    3    1       0 3.7222320 -0.8962503 0.1582893 -0.5019485
    ## 4    4    1       0 3.6309664 -0.8962503 0.1582893 -0.5019485
    ## 5    5    1       0 6.6701082 -0.8962503 0.1582893 -0.5019485
    ## 6    6    1       0 6.0159986 -0.8962503 0.1582893 -0.5019485

Now that `pdata` is properly formatted, we run the FETWFE estimator on
the simulated data.

``` r

library(fetwfe)

# Run the FETWFE estimator on the simulated data
result <- fetwfe(
  pdata = pdata,                        # The panel dataset
  time_var = "time",                    # The time variable
  unit_var = "unit",                    # The unit identifier
  treatment = "treated",                # The treatment dummy indicator
  response = "response",                # The response variable
  covs = c("cov1", "cov2", "cov3")      # The time-invariant covariates
)

# Display the average treatment effect estimates
summary(result)
```

    ## Summary of Fused Extended Two-Way Fixed Effects
    ## ================================================
    ## 
    ## Overall ATT: 30.1447  (SE = 4.1834, p = 5.772e-13, 95% CI = [21.9454, 38.3441])
    ## Selected: TRUE
    ## 
    ## CATT (preview) [simultaneous 95% CI]:
    ##  cohort estimate        se   ci_low  ci_high p_value selected
    ##       7 58.47380 0.2058408 57.98461 58.96299       0     TRUE
    ##      11 13.51282 0.2327565 12.95966 14.06598       0     TRUE
    ##      12 19.80008 0.1818839 19.36782 20.23234       0     TRUE
    ## 
    ## Event Study (preview) [simultaneous 95% CI]:
    ##  event_time n_cohorts   estimate        se     ci_low    ci_high      p_value
    ##           0         3   0.000000 0.0000000   0.000000   0.000000           NA
    ##           1         3   6.264086 0.5329726   4.849095   7.679077 6.806629e-32
    ##           2         3  11.431751 1.0211204   8.720774  14.142728 4.299350e-29
    ##           3         3  17.999813 1.5641837  13.847056  22.152571 1.209606e-30
    ##           4         3  22.850303 1.9925418  17.560296  28.140310 1.912067e-30
    ##           5         3  29.039506 2.5747846  22.203700  35.875312 1.677287e-29
    ##           6         3  34.069159 2.9439809  26.253172  41.885146 5.681642e-31
    ##           7         3  39.991666 3.6016546  30.429619  49.553713 1.203658e-28
    ##           8         3  46.442259 4.0662269  35.646817  57.237701 3.266890e-30
    ##           9         2  59.292932 8.3568019  37.106426  81.479439 6.530887e-12
    ##          10         1  89.962675 0.5271335  88.563186  91.362164 0.000000e+00
    ##          11         1  97.971849 0.4904118  96.669853  99.273846 0.000000e+00
    ##          12         1 108.046157 0.4904118 106.744160 109.348153 0.000000e+00
    ##          13         1 117.289182 0.5411248 115.852548 118.725817 0.000000e+00
    ## 
    ## Model Details:
    ##   Units (N)           : 30
    ##   Time periods (T)    : 20
    ##   Treated cohorts (G) : 3
    ##   Covariates (d)      : 3
    ##   Features (p)        : 223
    ##   Selected size       : 51
    ##   Lambda*             : 0.0132

When you run this code, the function internally performs all the
necessary data preparation, applies the fusion penalty via a bridge
regression (using the `grpreg` package), and returns a list with overall
and cohort-specific treatment effect estimates, standard errors (if
available), and additional diagnostics.

By default, the fusion penalty uses the within- and between-cohort
structure. You can also fuse treatment effects across cohorts by event
time (time since treatment) with `fusion_structure = "event_study"`, or
pass a custom fusion matrix. For guidance on when to prefer each option,
see
[`vignette("fusion_structure_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/fusion_structure_vignette.md).

### A “Real Data” Example

Next I illustrate FETWFE in an empirical context. I’ll use the `divorce`
data set from the `bacondecomp` package, which comes from the study by
Stevenson and Wolfers (2006) of unilateral (“no-fault”) divorce laws and
female suicide rates. It is a balanced state-year panel covering 51
states over 1964-1996, with the reforms adopted in a staggered,
scattered fashion across states. This is the empirical application in
Section 8 of Faletto (2025).

``` r

library(bacondecomp)  # for the example data

# Load the data and restrict to the female subset (`sex == 2`), the sample
# analyzed by Stevenson and Wolfers (2006).
data(divorce)
divorce_f <- divorce[divorce$sex == 2, ]

# - 'year' is the time period, 'st' is the unit (state) identifier;
# - 'changed' is already an absorbing 0/1 divorce-reform indicator;
# - 'suiciderate_elast_jag' is the elasticity-scaled female suicide rate.
# Three covariates enter as controls. fetwfe() automatically drops the 9 states
# already treated by 1964 (first-period-treated) and `murderrate` (missing in
# 1964 for one state); both are reported as warnings, suppressed here for
# brevity. The noise variances are supplied (precomputed by REML) and
# `cv_folds = 3` is used to keep the vignette build fast (the default is
# 10-fold cross-validation).
res <- suppressWarnings(fetwfe(
    pdata = divorce_f,
    time_var = "year",
    unit_var = "st",
    treatment = "changed",
    covs = c("murderrate", "lnpersinc", "afdcrolls"),
    response = "suiciderate_elast_jag",
    sig_eps_sq = 0.0344,
    sig_eps_c_sq = 0.1507,
    q = 0.5,
    cv_folds = 3
    ))

summary(res)
```

    ## Summary of Fused Extended Two-Way Fixed Effects
    ## ================================================
    ## 
    ## Overall ATT: -0.0567  (SE = 0.0254, p = 0.02564, 95% CI = [-0.1065, -0.0069])
    ## Selected: TRUE
    ## 
    ## CATT (preview) [simultaneous 95% CI]:
    ##  cohort    estimate          se       ci_low     ci_high    p_value selected
    ##    1969  0.00000000 0.000000000  0.000000000 0.000000000         NA    FALSE
    ##    1970 -0.42881038 0.304625577 -1.259511703 0.401890949 0.74975159     TRUE
    ##    1971 -0.02542304 0.031177103 -0.110441706 0.059595628 0.98617215     TRUE
    ##    1972 -0.01338821 0.009687594 -0.039805880 0.013029455 0.76757612     TRUE
    ##    1973 -0.06021773 0.023968337 -0.125578386 0.005142936 0.09194178     TRUE
    ##    1974 -0.02710123 0.013259709 -0.063259902 0.009057451 0.28410794     TRUE
    ##    1975  0.00000000 0.000000000  0.000000000 0.000000000         NA    FALSE
    ##    1976 -0.06525143 0.063956556 -0.239658308 0.109155445 0.94695055     TRUE
    ##    1977 -0.11875293 0.068241858 -0.304845644 0.067339793 0.49437837     TRUE
    ##    1980  0.00000000 0.000000000  0.000000000 0.000000000         NA    FALSE
    ##    1984  0.00000000 0.000000000  0.000000000 0.000000000         NA    FALSE
    ##    1985  0.14381234 0.050996956  0.004745754 0.282878924 0.03776203     TRUE
    ## 
    ## Note: only one unit in cohort(s) 1976, 1985. Their standard errors (and any
    ##   overall or event-study standard errors that include them) leave out the error
    ##   in those cohorts' average covariates and can be too small.
    ## 
    ## Event Study (preview) [simultaneous 95% CI]:
    ##  event_time n_cohorts      estimate          se      ci_low      ci_high
    ##           0        12  0.0000000000 0.000000000  0.00000000  0.000000000
    ##           1        12  0.0033610550 0.004147347 -0.00762745  0.014349559
    ##           2        12  0.0033610550 0.004147347 -0.00762745  0.014349559
    ##           3        12 -0.0063878668 0.009186399 -0.03072747  0.017951736
    ##           4        12 -0.0005576368 0.011118629 -0.03001673  0.028901458
    ##           5        12 -0.0005576368 0.011118629 -0.03001673  0.028901458
    ##           6        12 -0.0005576368 0.011118629 -0.03001673  0.028901458
    ##           7        12 -0.0145862548 0.013857763 -0.05130276  0.022130249
    ##           8        12 -0.0471257129 0.031644540 -0.13096874  0.036717318
    ##           9        12 -0.0471257129 0.031644540 -0.13096874  0.036717318
    ##          10        12 -0.0711842494 0.033353355 -0.15955483  0.017186331
    ##          11        12 -0.0711842494 0.033353355 -0.15955483  0.017186331
    ##          12        11 -0.0791537705 0.033241054 -0.16722680  0.008919264
    ##          13        10 -0.0814153068 0.034113780 -0.17180065  0.008970039
    ##          14        10 -0.0814153068 0.034113780 -0.17180065  0.008970039
    ##          15        10 -0.0814153068 0.034113780 -0.17180065  0.008970039
    ##          16        10 -0.0814153068 0.034113780 -0.17180065  0.008970039
    ##          17         9 -0.1074099006 0.035732630 -0.20208443 -0.012735370
    ##          18         9 -0.1074099006 0.035732630 -0.20208443 -0.012735370
    ##          19         9 -0.1180900721 0.042985390 -0.23198098 -0.004199166
    ##     p_value
    ##          NA
    ##  0.93671624
    ##  0.93671624
    ##  0.97024620
    ##  1.00000000
    ##  1.00000000
    ##  1.00000000
    ##  0.81789662
    ##  0.51721398
    ##  0.51721398
    ##  0.16917737
    ##  0.16917737
    ##  0.09719064
    ##  0.09595420
    ##  0.09595420
    ##  0.09595420
    ##  0.09595420
    ##  0.01833742
    ##  0.01833742
    ##  0.03856737
    ##   ... + 8 more event times.
    ## 
    ## Model Details:
    ##   Units (N)           : 42
    ##   Time periods (T)    : 33
    ##   Treated cohorts (G) : 12
    ##   Covariates (d)      : 2
    ##   Features (p)        : 908
    ##   Selected size       : 26
    ##   Lambda*             : 0.0008

``` r

# Average treatment effect on the treated units (% change on the elasticity-scaled female suicide rate)
100 * res$att_hat
```

    ## [1] -5.667955

``` r

# 95% confidence interval for ATT (% change on the elasticity-scaled female suicide rate)

low_att <- 100 * (res$att_hat - qnorm(1 - 0.05 / 2) * res$att_se)
high_att <- 100 * (res$att_hat + qnorm(1 - 0.05 / 2) * res$att_se)

c(low_att, high_att)
```

    ## [1] -10.6459863  -0.6899228

``` r

# Cohort average treatment effects and confidence intervals (% change on the
# elasticity-scaled female suicide rate). Several cohorts are pruned to exactly zero by the selection.

catt_df_pct <- res$catt_df
catt_df_pct[["estimate"]] <- 100 * catt_df_pct[["estimate"]]
catt_df_pct[["se"]] <- 100 * catt_df_pct[["se"]]
catt_df_pct[["ci_low"]] <- 100 * catt_df_pct[["ci_low"]]
catt_df_pct[["ci_high"]] <- 100 * catt_df_pct[["ci_high"]]

catt_df_pct
```

    ##    cohort   estimate         se       ci_low    ci_high    p_value selected
    ## 1    1969   0.000000  0.0000000    0.0000000  0.0000000         NA    FALSE
    ## 2    1970 -42.881038 30.4625577 -125.9511703 40.1890949 0.74975159     TRUE
    ## 3    1971  -2.542304  3.1177103  -11.0441706  5.9595628 0.98617215     TRUE
    ## 4    1972  -1.338821  0.9687594   -3.9805880  1.3029455 0.76757612     TRUE
    ## 5    1973  -6.021773  2.3968337  -12.5578386  0.5142936 0.09194178     TRUE
    ## 6    1974  -2.710123  1.3259709   -6.3259902  0.9057451 0.28410794     TRUE
    ## 7    1975   0.000000  0.0000000    0.0000000  0.0000000         NA    FALSE
    ## 8    1976  -6.525143  6.3956556  -23.9658308 10.9155445 0.94695055     TRUE
    ## 9    1977 -11.875293  6.8241858  -30.4845644  6.7339793 0.49437837     TRUE
    ## 10   1980   0.000000  0.0000000    0.0000000  0.0000000         NA    FALSE
    ## 11   1984   0.000000  0.0000000    0.0000000  0.0000000         NA    FALSE
    ## 12   1985  14.381234  5.0996956    0.4745754 28.2878924 0.03776203     TRUE

FETWFE estimates that adopting a unilateral divorce law is associated
with a decline in the elasticity-scaled female suicide rate. With
`cv_folds = 3` (used here to keep the vignette fast), the 95% confidence
interval excludes zero; with the default `cv_folds = 10` (as in the
README), it includes zero. The sign and order of magnitude match
Stevenson and Wolfers (2006), who found that these reforms reduced
female suicide. Unlike a fully fused fit, FETWFE’s selection step
retains heterogeneous cohort effects here: several adoption cohorts are
pruned to exactly zero while the rest carry nonzero, varying estimates,
so the rows of `res$catt_df` are no longer all identical.

Like the simulated example above, this fit includes covariates (the
`covs` argument). Because FETWFE regularizes the cohort-interacted
design through its bridge penalty, it accommodates covariates even on
this panel’s scattered, single-state adoption cohorts—a setting in which
the unpenalized extended two-way fixed effects fit,
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
is rank-deficient.

### Testing the zero-effect null

In applied work, you usually want to know whether a treatment effect is
statistically distinguishable from zero. The confidence intervals in
`catt_df` answer that implicitly. Any interval that excludes 0 rejects
`H_0: tau = 0` at level `alpha`, and under the default simultaneous
bands that error rate is controlled family-wise across cohorts. The
package also returns a per-cohort `p_value` matching whichever interval
you requested. Under the default `ci_type = "simultaneous"`, `p_value`
is the single-step p-value adjusted for multiplicity across cohorts,
matching the simultaneous band up to numerical integration error (see
[`?simultaneousCIs`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
and
[`vignette("simultaneous_cis_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/simultaneous_cis_vignette.md)).
Under `ci_type = "pointwise"`, it’s the two-sided Wald p-value
`2 * pnorm(-|estimate / se|)`. For the overall ATT, `att_p_value` is a
scalar Wald p-value, since there’s only one parameter and no
multiplicity. On
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
fits, you also get a logical `selected` flag for both the overall ATT
and each cohort.

For
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
with `0 < q < 1`, the `selected` flag gives you something stronger than
a standard confidence interval test. Under the restriction selection
consistency theorem (Theorem 6.2 of Faletto 2025), whenever
`tau_ATT(g, t)` and all the penalized differences that add up to it are
zero, the estimator returns exactly 0 with probability tending to 1.
(Theorem 6.2 requires `0 < q < 1`. It doesn’t apply to the `q = 1`
lasso, even though the package still returns a `selected` column.) When
`selected = FALSE` for a cohort under `0 < q < 1`, the asymptotic
conclusion is that the true effect is zero—a stronger statement than
what a standard CI gives you. The package reports this as an asymptotic
100% confidence interval of `{0}` and sets `p_value` to `NA`, because
`selected` already gives you the zero-effect conclusion. Caution:
`selected = TRUE` doesn’t show that the average effect is nonzero.
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
often keep a cohort whose average effect is zero, for example if its
effect varies with the covariates.
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
can also keep it if an earlier cohort has a nonzero effect, because it
shrinks the differences between the cohorts’ effects, not the effects
themselves. The interval and p-value are a better guide, but those from
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
can also wrongly point to an effect, most of all in small samples: the
penalty pulls the estimate toward the neighboring cohorts’ effects, and
the standard error doesn’t count that. As a check, compare with
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
which has no penalty. It needs more units than covariates in every
cohort and in the never-treated group.

``` r

# Cohort 3 has a true average effect of zero and its effect does not vary with covariates.
sim <- genCoefs(G = 3, T = 6, d = 2, density = 0.2, eff_size = 2, seed = 523)
dat <- simulateData(sim, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 523)
res_demo <- fetwfeWithSimulatedData(dat, verbose = FALSE)
res_demo$catt_df
```

    ##   cohort  estimate         se    ci_low  ci_high      p_value selected
    ## 1      2 0.7896993 0.13692624 0.4834753 1.095923 1.610710e-08     TRUE
    ## 2      3 0.0000000 0.00000000 0.0000000 0.000000           NA    FALSE
    ## 3      4 0.8286004 0.09790884 0.6096355 1.047565 2.606351e-17     TRUE

[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
sets cohort 3 to zero here because cohort 2’s effect is zero in its
first treated period. Cohort 2’s true effects by period are 0, 0, 0, 2,
and 2, or 0.8 on average. If its effect were 0.8 in every period,
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
would keep cohort 3 in this example, though with a p-value far above
0.05.

[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
applies bridge regression directly to the coefficients instead of the
fused restrictions used by
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md).
Under the bridge oracle property of Kock (2013), `selected = FALSE` for
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
with `0 < q < 1` gives an analogous asymptotic zero-effect conclusion,
though under a different sparsity assumption than Theorem 6.2 uses for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
(and again without applying at `q = 1`). Because neither
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
nor
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
has a selection step, they omit the `selected` column. Their `p_value`
column still follows the same `ci_type` convention described above.

Keep in mind that the asymptotic 100% CI of `{0}` is an `N -> infinity`
result. In small samples, it’s better to read `selected` and `p_value`
together instead of relying on either one alone (keeping the
shrinkage-bias caution above in mind for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).
Even when `selected = TRUE`, the standard CI can still cover zero—the
selection step didn’t prune the cohort, while the interval reflects
estimation uncertainty around the magnitude.

### Per-cohort, per-event-time, and per-(cohort, time) accessors

You can also pull out the per-cohort estimates from `res$catt_df` with
[`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md),
which mirrors
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
for event-time effects. Both functions share the same documentation
style
([`?cohortStudy`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md),
[`?eventStudy`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md))
and return data frames that work with
[`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html):

``` r

cs <- cohortStudy(res_demo)
cs
```

    ##   cohort  estimate         se    ci_low  ci_high      p_value selected
    ## 1      2 0.7896993 0.13692624 0.4834753 1.095923 1.610710e-08     TRUE
    ## 2      3 0.0000000 0.00000000 0.0000000 0.000000           NA    FALSE
    ## 3      4 0.8286004 0.09790884 0.6096355 1.047565 2.606351e-17     TRUE

``` r

broom::tidy(cs)
```

    ##       term  estimate  std.error statistic      p.value  conf.low conf.high
    ## 1 cohort_2 0.7896993 0.13692624  5.767334 1.610710e-08 0.4834753  1.095923
    ## 2 cohort_3 0.0000000 0.00000000        NA           NA 0.0000000  0.000000
    ## 3 cohort_4 0.8286004 0.09790884  8.462978 2.606351e-17 0.6096355  1.047565
    ##   selected
    ## 1     TRUE
    ## 2    FALSE
    ## 3     TRUE

[`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
returns the same rows and columns as `res$catt_df`, adding an extra
`"cohortStudy"` S3 class on top so
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) can convert
it into standard `broom` columns. Because the underlying `catt_df` class
is still there, the error messages that catch the older Title-Case
column names still fire.

If you want the fully disaggregated effects with one row per
`(cohort, time)` cell, use
[`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md).
That’s the finest-grained view.
[`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
averages each cohort’s cells over time, and
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
averages over cohorts at each event time, whereas
[`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
doesn’t average across either axis:

``` r

cta <- cohortTimeATTs(res_demo)
head(cta)
```

    ##   cohort time estimate        se   ci_low  ci_high      p_value selected
    ## 1      2    2 0.000000 0.0000000 0.000000 0.000000           NA    FALSE
    ## 2      2    3 0.000000 0.0000000 0.000000 0.000000           NA    FALSE
    ## 3      2    4 0.000000 0.0000000 0.000000 0.000000           NA    FALSE
    ## 4      2    5 1.974248 0.3423156 1.303322 2.645175 8.053549e-09     TRUE
    ## 5      2    6 1.974248 0.3423156 1.303322 2.645175 8.053549e-09     TRUE
    ## 6      3    3 0.000000 0.0000000 0.000000 0.000000           NA    FALSE

Its standard errors are recomputed from the fit the same way
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
computes them. Since each cell is a single coefficient, the
cohort-probability sampling variance that enters
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)’s
pooled SEs is identically zero here. Confidence intervals and p-values
are pointwise, and any cell the fusion penalty zeroed out has
`estimate = 0` and `selected = FALSE`.
[`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html) works
here too (`term = "cohort_<g>_time_<t>"`). If you want simultaneous
(family-wise) bands over all post-treatment `(cohort, time)` cells, call
`simultaneousCIs(res_demo, family = "all_post_treatment")`.

``` r

head(broom::tidy(cta))
```

    ##              term time estimate std.error statistic      p.value conf.low
    ## 1 cohort_2_time_2    2 0.000000 0.0000000        NA           NA 0.000000
    ## 2 cohort_2_time_3    3 0.000000 0.0000000        NA           NA 0.000000
    ## 3 cohort_2_time_4    4 0.000000 0.0000000        NA           NA 0.000000
    ## 4 cohort_2_time_5    5 1.974248 0.3423156  5.767334 8.053549e-09 1.303322
    ## 5 cohort_2_time_6    6 1.974248 0.3423156  5.767334 8.053549e-09 1.303322
    ## 6 cohort_3_time_3    3 0.000000 0.0000000        NA           NA 0.000000
    ##   conf.high selected
    ## 1  0.000000    FALSE
    ## 2  0.000000    FALSE
    ## 3  0.000000    FALSE
    ## 4  2.645175     TRUE
    ## 5  2.645175     TRUE
    ## 6  0.000000    FALSE

### Plotting the effects

The built-in [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
method draws the effects and their confidence intervals directly. By
default it shows the event-study view (`type = "event_study"`), and you
can pass `type = "catt"` for the per-cohort view:

``` r

plot(res_demo, type = "event_study")
```

![](fetwfe_files/figure-html/plot-event-study-1.png)

Each point is the average treatment effect at a given number of periods
since adoption (the **event time**), along with its confidence interval.
The plot starts at event time 0 (treatment onset) and tracks how the
effect changes over the post-treatment periods. Because FETWFE doesn’t
estimate pre-treatment placebo coefficients (see
[`?eventStudy`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)),
there’s no pre-trends panel here. If you switch to `type = "catt"`, you
get the per-cohort effects, where any cohort the fusion penalty pooled
to zero appears pinned at zero. (When you want full `ggplot2` control,
you can use the `broom` workflow in the next section instead.)

### Tidy outputs with broom

If you use the tidyverse, the fitted object also works with the
[broom](https://broom.tidymodels.org/) package.
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) reshapes the
overall ATT and per-cohort CATTs into a long data frame with the
standard `term`, `estimate`, `std.error`, `statistic`, `p.value`,
`conf.low`, and `conf.high` columns, plus a `selected` flag (see
“Testing the zero-effect null” above):

``` r

library(broom)

tidy_res <- tidy(result)
tidy_res
```

    ##        term estimate std.error  statistic      p.value conf.low conf.high
    ## 1       ATT 30.14474 4.1834186   7.205768 5.771746e-13 21.94540  38.34409
    ## 2  Cohort 7 58.47380 0.2058408 284.072885 0.000000e+00 57.98461  58.96299
    ## 3 Cohort 11 13.51282 0.2327565  58.055593 0.000000e+00 12.95966  14.06598
    ## 4 Cohort 12 19.80008 0.1818839 108.861131 0.000000e+00 19.36782  20.23234
    ##   selected
    ## 1     TRUE
    ## 2     TRUE
    ## 3     TRUE
    ## 4     TRUE

[`glance()`](https://generics.r-lib.org/reference/glance.html) returns a
one-row model summary with panel counts, bridge-regression tuning,
variance components, and inference settings:

``` r

glance(result)
```

    ##   nobs n_units n_periods n_cohorts n_covs n_features lambda_star
    ## 1  600      30        20         3      3        223   0.0132345
    ##   lambda_star_model_size lambda_selection cv_folds cv_seed sig_eps_sq
    ## 1                     51               cv       10     600  0.9715147
    ##   sig_eps_c_sq alpha se_type indep_counts_used
    ## 1     90.72021  0.05 default             FALSE

[`augment()`](https://generics.r-lib.org/reference/augment.html) appends
`.fitted` and `.resid` columns to your panel. It aligns rows
automatically to the design the estimator actually fit on, so you can
pass the same raw `pdata` you handed to
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md):

``` r

head(augment(result, data = pdata))
```

    ##   time unit treated  response       cov1      cov2       cov3  .fitted
    ## 1    1    1       0 1.3403587 -0.8962503 0.1582893 -0.5019485 16.30194
    ## 2    2    1       0 0.2842639 -0.8962503 0.1582893 -0.5019485 17.51845
    ## 3    3    1       0 3.7222320 -0.8962503 0.1582893 -0.5019485 18.15209
    ## 4    4    1       0 3.6309664 -0.8962503 0.1582893 -0.5019485 19.29928
    ## 5    5    1       0 6.6701082 -0.8962503 0.1582893 -0.5019485 20.33016
    ## 6    6    1       0 6.0159986 -0.8962503 0.1582893 -0.5019485 21.35749
    ##      .resid
    ## 1 -14.96158
    ## 2 -17.23418
    ## 3 -14.42985
    ## 4 -15.66831
    ## 5 -13.66005
    ## 6 -15.34149

From there, you can send the tidied output straight into `ggplot2` or
`modelsummary` without looking up the package’s class documentation:

``` r

library(ggplot2)
tidy_res |> 
  dplyr::filter(term != "ATT") |>
  # Remove non-digits to extract the number, then reorder the factor levels
  dplyr::mutate(term = reorder(term, as.numeric(gsub("\\D", "", term)))) |>
  ggplot(aes(x = term, y = estimate)) +
  geom_pointrange(aes(ymin = conf.low, ymax = conf.high)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = NULL, y = "Cohort treatment effect", title = "Cohort ATTs")
```

![](fetwfe_files/figure-html/tidy-plot-1.png)

To see how to simulate panel data with
[fetwfe](https://gregfaletto.github.io/fetwfePackage/), check out
[`vignette("simulation_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/simulation_vignette.md).

## Conclusion

This should be enough to get you started using
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
on your own data. Please feel free to [reach
out](https://gregoryfaletto.com/about/) if you have any questions or
feedback or run into any issues using the package. You can also [create
an issue](https://github.com/gregfaletto/fetwfePackage/issues) if you
think there’s a bug in the package or you’d like to request a feature.
**Thanks so much for checking out the package!**

## References

- Faletto, G. (2025). Fused Extended Two-Way Fixed Effects for
  Difference-in-Differences with Staggered Adoptions. [arXiv preprint
  arXiv:2312.05985](https://arxiv.org/abs/2312.05985).
- Flack, E., & Jee, E. (2020). bacondecomp: Goodman-Bacon Decomposition.
  R package version 0.1.1.
  <https://CRAN.R-project.org/package=bacondecomp>.
- Kock, A. B. (2013). Oracle Efficient Variable Selection in Random and
  Fixed Effects Panel Data Models. *Econometric Theory*, 29(1), 115-152.
- Stevenson, B., & Wolfers, J. (2006). Bargaining in the Shadow of the
  Law: Divorce Laws and Family Distress. *The Quarterly Journal of
  Economics*, 121(1), 267-288.
