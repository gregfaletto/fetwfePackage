# Coming from did or etwfe? Bringing your data into fetwfe

The two most widely used R packages for difference-in-differences with
staggered adoptions are [**`did`**](https://bcallaway11.github.io/did/),
implementing Callaway and Sant’Anna (2021), and
[**`etwfe`**](https://grantmcdermott.com/etwfe/), implemented by Grant
McDermott from Wooldridge (2021). If your panel is already set up for
either package, `fetwfe` ships one-line converters so you can try the
fused estimator without reshaping your data:

- [`attgtToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/attgtToFetwfeDf.md)
  for a panel formatted for
  [`did::att_gt()`](https://bcallaway11.github.io/did/reference/att_gt.html).
- [`etwfeToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeToFetwfeDf.md)
  for a panel formatted for
  [`etwfe::etwfe()`](https://grantmcdermott.com/etwfe/reference/etwfe.html).

Both functions take a long panel along with the column names you already
use. Each returns a data frame with the `time_var`, `unit_var`,
`treatment`, and `response` columns that
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
expects. Under the hood, they build the absorbing treatment indicator,
drop units already treated in the first period, and rename the columns
for you.

(The runnable examples below use the `did` package’s `mpdta` dataset.
Install `did` if you’d like to reproduce them.)

## From `did`

[`did::att_gt()`](https://bcallaway11.github.io/did/reference/att_gt.html)
identifies a panel by its outcome `yname`, time `tname`, unit `idname`,
and **first-treated cohort** `gname`, using `0` for never-treated units.
Let’s look at the classic `mpdta` dataset, which tracks county-level
teen employment and the minimum wage:

``` r

library(did)
data(mpdta)
head(mpdta[, c("countyreal", "year", "first.treat", "lemp")])
#>     countyreal year first.treat     lemp
#> 866       8001 2003        2007 8.461469
#> 841       8001 2004        2007 8.336870
#> 842       8001 2005        2007 8.340217
#> 819       8001 2006        2007 8.378161
#> 827       8001 2007        2007 8.487352
#> 937       8019 2003        2007 4.997212
```

One line converts it, and then you fit
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
as usual:

``` r

library(fetwfe)

fdf <- attgtToFetwfeDf(
    mpdta,
    yname = "lemp",
    tname = "year",
    idname = "countyreal",
    gname = "first.treat"
)

res <- fetwfe(
    pdata = fdf,
    time_var = "time_var",
    unit_var = "unit_var",
    treatment = "treatment",
    response = "response"
)

round(c(ATT = res$att_hat, SE = res$att_se), 4)
#>     ATT      SE 
#> -0.0413  0.0131
```

## From `etwfe`

[`etwfe::etwfe()`](https://grantmcdermott.com/etwfe/reference/etwfe.html)
works on the same long-panel shape, where you specify the outcome on the
left-hand side of `fml`, the time column in `tvar`, the first-treated
cohort in `gvar` (again `0` for never-treated units), and an optional
unit identifier in `ivar` for unit fixed effects. The parallel converter
[`etwfeToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeToFetwfeDf.md)
takes those four column names directly as `yvar`, `tvar`, `idvar`, and
`gvar`. Since `mpdta` is already in that shape (`first.treat` is the
cohort variable), it converts identically:

``` r

edf <- etwfeToFetwfeDf(
    mpdta,
    yvar = "lemp",
    tvar = "year",
    idvar = "countyreal",
    gvar = "first.treat"
)

# Byte-identical to the fetwfe-ready panel from the did converter above:
identical(edf, fdf)
#> [1] TRUE
```

## What `fetwfe` adds

Both `did` and `etwfe` return the full set of cohort-by-time
(group-time) treatment effects. FETWFE starts from that same saturated
extended two-way fixed effects model and adds two things:

- It **fuses** effects that are statistically similar across neighboring
  cohorts and time periods. That gives you a data-driven bias-variance
  trade-off—using fewer effective parameters when the data support
  pooling, while keeping heterogeneity when they don’t.
- It returns an **overall ATT with asymptotically valid standard errors
  and confidence intervals after that selection**, along with per-cohort
  and event-study breakdowns via
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
  and
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  and family-wise simultaneous confidence bands via
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md).

So the converters let you keep your existing data pipeline and run the
fused estimator alongside your `did` or `etwfe` results. For the full
workflow, see
[`vignette("fetwfe", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/fetwfe.md).
To read about choosing a fusion penalty, see
[`vignette("fusion_structure_vignette", package = "fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/fusion_structure_vignette.md).

## References

- Callaway, B. and Sant’Anna, P. H. C. (2021). Difference-in-Differences
  with multiple time periods. *Journal of Econometrics*, 225(2),
  200–230.
- Wooldridge, J. M. (2021). Two-way fixed effects, the two-way Mundlak
  regression, and difference-in-differences estimators. SSRN Working
  Paper No. 3906345.
- Faletto, G. (2025). *Fused Extended Two-Way Fixed Effects for
  Difference-in-Differences with Staggered Adoptions*.
  [arXiv:2312.05985](https://arxiv.org/abs/2312.05985).
