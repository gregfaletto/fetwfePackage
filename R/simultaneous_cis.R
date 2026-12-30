# Parametric simultaneous CIs over treatment-effect families for
# fetwfe / etwfe / betwfe / twfeCovs.

# NSE column names for ggplot2::aes() in plot.simultaneous_cis() (R CMD check).

#' @importFrom mvtnorm qmvnorm pmvnorm GenzBretz
NULL

utils::globalVariables(c(
	"effect_idx",
	"estimate",
	"effect",
	"simultaneous_ci_low",
	"simultaneous_ci_high",
	"pointwise_ci_low",
	"pointwise_ci_high"
))

#' Parametric simultaneous (1 - alpha) confidence intervals over a family of
#' treatment effects
#'
#' @description
#' Computes simultaneous (family-wise) confidence intervals for a
#' user-specified family of treatment effects from a fitted FETWFE / ETWFE /
#' BETWFE / twfeCovs object. The simultaneous critical value `c_{1 - alpha}`
#' is the `(1 - alpha)` quantile of `max_k |Z_k|` where `Z` follows a
#' multivariate normal with correlation matrix `cov2cor(Sigma)`; it is
#' computed deterministically via `mvtnorm::qmvnorm()`. In fixed dimensions,
#' the family of linear combinations of treatment-effect estimates is
#' asymptotically multivariate normal with a covariance estimable from the
#' package's existing variance machinery (for fixed-weight and two-sample
#' cohort-weight families, scalar results are Theorems 6.4(a)--(b) and D.2(b)
#' of Faletto 2025; joint normality follows by the Cramer-Wold device); no
#' high-dimensional correction is needed in that regime.
#'
#' The pointwise critical value `qnorm(1 - alpha/2)` (per-effect coverage) and
#' the Bonferroni-conservative critical value `qnorm(1 - alpha/(2K))`
#' (family-wise coverage with no correlation assumption) are returned for side-by-side
#' comparison. Under `method = "analytic"`, the simultaneous critical value
#' always lies between them (typically smaller than Bonferroni when `K > 1` and
#' effects are correlated, as in difference-in-differences, where effects share
#' the regression-coefficient variance piece).
#' Under `method = "bootstrap"`, `$critical_value` is floored at the pointwise
#' value but is not capped above at the Gaussian Bonferroni value because
#' finite-sample multiplier distributions are non-Gaussian and subject to
#' Monte-Carlo error.
#'
#' @param result A fitted object of class `"fetwfe"`, `"fetwfe_etwfe"`, `"betwfe"`,
#'   or `"twfeCovs"`.
#' @param family Character; one of `"event_study"`, `"cohort"`,
#'   `"all_post_treatment"`, or `"custom"`. See Details for each family's
#'   resolution. For `"twfeCovs"` objects (which fit one pooled effect per
#'   cohort with no per-`(g, t)` or event-time structure), only
#'   `family = "cohort"` and `family = "custom"` are supported (`"event_study"`
#'   and `"all_post_treatment"` raise an error).
#' @param alpha Numeric in `(0, 1)`; significance level. Default `NULL`, which
#'   inherits the fit's own `alpha` (the level its `catt_df` / displayed
#'   simultaneous bands were built at), so `simultaneousCIs(fit)` reproduces the
#'   fit's shown simultaneous bounds. Pass an explicit value to override.
#' @param contrasts For `family = "custom"`, a `K x num_treats` matrix whose
#'   rows give the `K` linear combinations of the underlying per-`(g, t)`
#'   treatment-effect vector (the `multcomp::glht()` convention; `num_treats`
#'   is the number of estimated effects, equal to `G` for `twfeCovs`). Ignored
#'   for the other families. Note that the `"custom"` family omits the
#'   cohort-probability variance term (`Sigma_2 = 0`), so a custom contrast
#'   that pools across cohorts in a probability-weighted way is
#'   anti-conservative (its band can under-cover). Only `family = "event_study"`
#'   carries that term, for event-time effects pooled across cohorts; no family
#'   adds it to a custom contrast.
#' @param method Character; how the simultaneous critical value is computed.
#'   `"analytic"` (default) uses the exact multivariate-normal sup-t quantile via
#'   `mvtnorm::qmvnorm()`. `"bootstrap"` uses the multiplier bootstrap of
#'   Chernozhukov, Chetverikov & Kato (2013): it perturbs the per-unit influence
#'   functions and reads the sup-t critical value off the bootstrap
#'   distribution. The two are asymptotically equivalent; the bootstrap scales
#'   better to large effect families and is heteroskedasticity/cluster-robust by
#'   construction (it always reports cluster-robust per-unit standard errors,
#'   regardless of the fit's `se_type`). `method = "bootstrap"` supports all four
#'   families (for `"twfeCovs"` fits, only `"cohort"` and `"custom"` are
#'   defined). A second, independent multiplier stream perturbs the per-unit
#'   influence functions of the estimated cohort probabilities (for
#'   `family = "event_study"`) and of the estimated covariate means of the
#'   cohorts (for fits with covariates), matching the analytic variance
#'   `Sigma = Sigma_1 + Sigma_2 + Sigma_3` (see *Joint covariance* in Details).
#'   When the (full)
#'   design is **high-dimensional (`p >= NT`)** -- where the analytic Gram inverse
#'   need not exist -- the bootstrap uses the full-design **desparsified**
#'   construction, with per-effect nodewise directions. This desparsified
#'   `p >= NT` band path (`fetwfe()` fits only) generalizes the scalar
#'   debiased construction --- whose overall-ATT coverage is validated
#'   near-nominally in simulation --- to a family of functionals. Its
#'   family-wise coverage is likewise validated near-nominally (shown in a
#'   revision of Faletto (2025) in preparation; see
#'   `vignette("inference_vignette")`):
#'   ~0.92 over the **event-study** family (`K = 7`) at the `p >= NT`
#'   simulation anchor in `vignette("simultaneous_cis_vignette")`, the band
#'   sibling of the scalar result (~0.94); the cohort and
#'   all-post-treatment families use the same construction but were not
#'   separately simulated. The treatment effects in these simulations do not vary
#'   with the covariates. If they do, the lasso shrinks the estimated interactions
#'   toward zero, so `Sigma_3` is estimated too small and the band can
#'   under-cover. As with the scalar, validity rests on the sparsity /
#'   restricted-eigenvalue primitives (assumed, not proved), so inspect the
#'   returned `feasibility` / `converged` diagnostics. The
#'   desparsified path covers all
#'   four families (a high-dimensional `family = "event_study"` fit additionally
#'   carries the propensity channel `F_pi`). In the high-dimensional regime the
#'   band is centered on the **debiased** estimate (the high-dimensional FETWFE
#'   theory correction), not
#'   the post-selection bridge estimate; fixed-p bands center on the fit's own
#'   effect estimates. Because this desparsified bootstrap band is
#'   built from the empirical per-unit influence function -- needing neither GLS
#'   whitening nor `sig_eps_sq` -- it also accepts a high-dimensional
#'   **`gls = FALSE`** fetwfe fit (`calc_ses = FALSE`). `method = "analytic"`
#'   still requires valid analytic SEs (a `q < 1`, `gls = TRUE`, rank-satisfied
#'   fit).
#'   **Which method is valid at `p >= NT` is a property of the function rather
#'   than of this argument alone; see the "High-dimensional (`p >= NT`) bands"
#'   paragraph of Details, which also documents the warning such a call emits.**
#' @param B Integer; number of multiplier-bootstrap replicates
#'   (`method = "bootstrap"` only). Must be a positive integer no greater than
#'   `.Machine$integer.max`. Default `1000`.
#' @param seed Optional integer within `+/- .Machine$integer.max`. If supplied,
#'   the bootstrap draws are
#'   reproducible (the ambient random-number stream is saved and restored around
#'   them). If `NULL` (default), the draws come from the ambient generator, so
#'   results vary run to run. Ignored when `method = "analytic"`.
#' @param multiplier Character; the multiplier-weight distribution for the
#'   bootstrap: `"rademacher"` (default, `+/-1`), `"mammen"` (the Mammen 1993
#'   two-point distribution), or `"webb"` (the Webb 2013 six-point distribution,
#'   preferred with very few clusters). Ignored when `method = "analytic"`.
#' @param lambda_c,riesz_max_iter,riesz_tol Controls for the high-dimensional
#'   (`p >= NT`) bootstrap, where each effect's debiasing direction is a nodewise
#'   (desparsified-lasso) `riesz_lasso()` solve. `lambda_c` is the leading
#'   constant of the penalty `lambda_node = lambda_c * max(|a|) * sqrt(log p / N)`:
#'   either a single finite positive number (the default `1.0` = theory scale) or
#'   the string `"cv"`, which selects the constant **per fit** by cross-validation
#'   (on the overall-ATT direction, so one constant serves every band effect;
#'   #295). **Smaller
#'   fixed values can leave directions infeasible (a warning fires and those bands
#'   are unreliable).** The default
#'   stays the fixed `1.0`; the family-wise coverage validated in simulation
#'   used the `"cv"` selector (`lambda_c` ~ 0.54, feasibility 1.0).
#'   `riesz_max_iter` must be a single positive integer no greater than
#'   `.Machine$integer.max` (default `5000L`), and `riesz_tol` must be a single
#'   finite positive number (default `1e-9`). All three are unused, but still
#'   validated, unless `result` is a `fetwfe()` fit with `p >= NT` and
#'   `method = "bootstrap"`.
#' @param cv_time_budget Numeric; a wall-clock backstop (in seconds) for the
#'   `lambda_c = "cv"` cross-validation. `Inf` (the default) leaves selection
#'   fully deterministic /
#'   reproducible; a finite value stops the CV early and falls back to the theory
#'   scale (`lambda_c = 1.0`) with a warning, so an adversarial high-dimensional
#'   draw cannot spin indefinitely. Whether a finite budget fires depends
#'   on machine speed, so the result can too. Unused, but still validated,
#'   unless `result` is a `fetwfe()` fit with `p >= NT`, `method = "bootstrap"`,
#'   and `lambda_c = "cv"`.
#' @return An object of S3 class `"simultaneous_cis"`: a list with
#'   \describe{
#'     \item{ci}{A data frame with columns `effect`, `estimate`,
#'       `simultaneous_ci_low`, `simultaneous_ci_high`, `pointwise_ci_low`,
#'       `pointwise_ci_high` (one row per effect in the family).}
#'     \item{adjusted_p_values}{Numeric vector of length `K`: the single-step
#'       multiplicity-adjusted (family-wise) p-value for each effect, the
#'       dual of the simultaneous band up to numerical integration error (a
#'       coefficient lies outside the `(1 - alpha)` band when its adjusted
#'       p-value is `< alpha`, though boundary statistics can occasionally fall
#'       on opposite sides due to `GenzBretz` integration error). Computed via
#'       `mvtnorm::pmvnorm()` over the same correlation matrix the band uses
#'       (or, in the conservative fallback described in Details, the
#'       Bonferroni adjustment `min(1, K * pointwise_p)`). `NA` for degenerate
#'       effects. (#200)}
#'     \item{critical_value}{The simultaneous critical value `c_{1 - alpha}`
#'       (or, in the conservative fallback described in Details, the Bonferroni
#'       critical value `qnorm(1 - alpha/(2K))`).}
#'     \item{pointwise_critical_value}{`qnorm(1 - alpha/2)`, for reference.}
#'     \item{bonferroni_critical_value}{`qnorm(1 - alpha/(2K))`, for reference.}
#'     \item{family}{The requested family (character).}
#'     \item{alpha}{The significance level used.}
#'     \item{K}{The number of effects in the family (integer).}
#'   }
#'   For `method = "bootstrap"` the list additionally carries `method`, `B`,
#'   `seed`, `multiplier`, and `regime` (`"fixed-p"` or `"high-dimensional"`); the
#'   `critical_value` is the bootstrap sup-t quantile and the standard errors
#'   backing `ci` are the cluster-robust per-unit ones (so for a non-`cluster` fit
#'   the bootstrap band may differ from the analytic homoskedastic band). A
#'   `"high-dimensional"` fit additionally carries per-effect `feasibility`,
#'   `converged`, and `lambda_node` (the nodewise-direction diagnostics), plus
#'   `lambda_c` (the leading constant used) and `lambda_c_selection` (`"fixed"`
#'   or `"cv"`). When `lambda_c = "cv"` it also carries `lambda_cv`, the
#'   cross-validation diagnostics (the grid, the per-grid feasibility flags and CV
#'   losses, and whether the theory-scale fallback fired).
#' @details
#' **Family resolution and `K`.** `"event_study"` resolves to one effect per
#' post-treatment event time `e` from 0 to `T - 2` that at least one cohort
#' reaches (`K <= T - 1`); `"cohort"` to one effect per treated cohort
#' (`K = G`); `"all_post_treatment"` to one effect per `(g, t)` cell
#' (`K = num_treats`); `"custom"` to the `K = nrow(contrasts)` user-supplied
#' contrasts. For `"twfeCovs"` fits, only `"cohort"` and `"custom"` are
#' supported.
#'
#' **Joint covariance.** The `K x K` covariance
#' `Sigma = Sigma_1 + Sigma_2 + Sigma_3` is
#' reconstructed at call time from the fit's stored slots (design matrix,
#' selected support, `theta_hat` / `beta_hat`, `cohort_probs_overall`,
#' `sig_eps_sq`). `Sigma_1` is the regression-coefficient piece. `Sigma_2` is
#' the cohort-probability piece, which is non-zero only for
#' `family = "event_study"`, whose effects pool across cohorts weighted by the
#' estimated cohort probabilities. `Sigma_3` is the piece from the estimated
#' covariate means of the cohorts, which is 0 without covariates (see `att_se` in
#' [fetwfe()]). A cohort with a single unit adds nothing to `Sigma_3`, so the
#' intervals for its effects are too narrow if they vary with the covariates.
#' The three pieces generalize the package's per-point variance
#' machinery (the same machinery `eventStudy()` uses). By construction
#' `sqrt(diag(Sigma))` equals the package's existing per-point standard errors
#' for the corresponding effects. The `Sigma` blocks are not persisted on the
#' fit; re-derivation is sub-second.
#'
#' **Degenerate effects.** On every band built from the selected support, which
#' is every band but the desparsified one a high-dimensional `fetwfe()` fit gets
#' under `method = "bootstrap"`, an effect whose entire contribution to that
#' support is zeroed by the bridge penalty has a standard error of exactly 0 by
#' construction, so its simultaneous and pointwise CIs collapse to a point at
#' the estimate and it is excluded from the joint correlation matrix. A signed
#' `"custom"` contrast whose weights cancel on that support is degenerate too:
#' its estimate and standard error are exactly 0 or rounding error, so which
#' side of zero its point-sized interval falls on carries no information, and
#' its `NA` adjusted p-value is the signal.
#'
#' **High-dimensional (`p >= NT`) bands.** One route out of the four is
#' uniformly valid: a `fetwfe()` fit under
#' `method = "bootstrap"`. That is the full-design desparsified multiplier
#' bootstrap band, whose family-wise coverage is near nominal in simulations
#' whose treatment effects do not vary with the covariates (shown in a revision
#' of Faletto (2025) in preparation; see `vignette("inference_vignette")`; the
#' `method` entry says what can happen if they do).
#'
#' Every other `p >= NT` combination returns the fixed-`p` **post-selection**
#' band on the selected support instead, and that band is not valid there: a
#' #308 coverage study measures it at roughly 0.09 against 0.95 nominal, **even
#' when the selected support is low-dimensional**, because the bridge shrinks
#' the band center toward zero and the post-selection standard error understates
#' variability. Sparsity does not rescue it; only debiasing does. Concretely
#' this covers a non-`fetwfe()` fit (e.g. `betwfe()`) on **either** method --
#' the desparsified construction is `fetwfe()`-only, so no valid
#' high-dimensional band exists for those estimators -- and a `fetwfe()` fit on
#' the `method = "analytic"` **default**, where the remedy is simply to pass
#' `method = "bootstrap"`.
#'
#' The band is still returned rather than replaced by an error, but every such
#' call **emits a warning** naming the applicable remedy. The warning is a
#' classed condition, `"fetwfe_highdim_postselection_band"`, so it can be caught
#' or muffled precisely:
#'
#' \preformatted{
#' withCallingHandlers(
#'   simultaneousCIs(fit),
#'   fetwfe_highdim_postselection_band = function(w) invokeRestart("muffleWarning")
#' )
#' }
#'
#' [eventStudy()] signals the same condition, for the same reason. It does
#' **not** fire at fit time (a `ci_type = "simultaneous"` fit is silent), nor
#' inside `print()`, `summary()`, or `plot()`, all three of which muffle it;
#' instead, on `p >= NT` fits with computed standard errors (including
#' `ci_type = "pointwise"` fits), `print()` and `summary()` render a two-line
#' post-selection caveat under their CATT preview and `plot()` renders the same
#' two-line caveat as its ggplot caption when intervals are drawn (see
#' [plot.fetwfe()]). It also
#' does not fire on the `p >= NT` all-zero-support path, which returns a
#' degenerate band and carries its own (#304) condition already.
#'
#' A `gls = FALSE` (`calc_ses = FALSE`) high-dimensional `fetwfe()` fit has no
#' analytic standard errors at all, so `method = "analytic"` errors there rather
#' than warning; `method = "bootstrap"` still works, because the desparsified
#' band is built from the empirical per-unit influence function.
#'
#' **Theoretical grounding.** Fixed-dimensional asymptotic Gaussianity
#' guarantees joint asymptotic normality (for fixed-weight and two-sample
#' cohort-weight linear combinations, scalar results are Theorems 6.4(a)--(b)
#' and D.2(b) of Faletto 2025; joint normality follows by the Cramer-Wold
#' device). For the cohort sample proportions that the package uses as weights,
#' the errors behind `Sigma_1`, `Sigma_2` and `Sigma_3` are asymptotically
#' uncorrelated (shown in a revision of Faletto (2025) in preparation; see
#' `vignette("inference_vignette")`).
#'
#' **Conservative fallback.** The function falls back to Bonferroni-corrected
#' pointwise CIs only when the fit was made with `se_type = "conservative"`
#' and without `indep_counts`, under the default `method = "analytic"`: the
#' Cauchy-Schwarz upper bound used for the conservative scalar SE does not
#' generalize to a `K x K` covariance matrix. It then emits a brief
#' `message()`, and `$critical_value` is the Bonferroni value. Two cases are
#' handled before this branch: a fit without standard errors stops, and an
#' all-zeroed support returns the degenerate band.
#'
#' **Numerical integration.** The critical value is computed via
#' `mvtnorm::qmvnorm()` and the dual adjusted p-values via `mvtnorm::pmvnorm()`
#' using `mvtnorm::GenzBretz()` with `maxpts` scaled to the non-degenerate
#' family size `m` as `min(25000 * m, 2000000)` (raised to `min(4 * maxpts,
#' 2000000)` as the initial critical-value budget when `m < 8` and
#' `abseps < 1e-3`, i.e., for `alpha < 0.04`). The
#' absolute error tolerance `abseps` is `min(1e-3, alpha / 40)` for `m < 8` and
#' `min(1e-3, alpha / 10)` for `m >= 8` in `qmvnorm()` (which retains its
#' default probit-scale `ptol = 0.001`; even when integrals converge within
#' `abseps`, `ptol` can leave a residual of up to about 0.04% on the critical
#' value), and adaptively `min(1e-3, max(1e-4, m * p / 10))` for each adjusted
#' p-value, where `p` is the effect's pointwise p-value (this tightens below
#' `1e-3` only where the Bonferroni bound `m * p < 0.01`, flooring at `1e-4`).
#' Completion status is checked for the critical value (via `qmvnorm()`'s
#' status message and a verification `pmvnorm()` call at the returned quantile,
#' which also checks that the tail-probability deviation
#' `|P(max |Z| <= q) - (1 - alpha)|` is at most `2 * min(1e-3, alpha / 10)`) and
#' for each adjusted-p-value integral (`qmvnorm()`'s internal evaluations are
#' not checked). A critical-value tolerance or deviation miss, or an
#' adjusted-p-value integral that stops short of `abseps`, is retried once at
#' 4 times its initial budget (capped at `2000000`, so up to `min(16 * 25000 * m,
#' 2000000)` for small-`m` critical values below `alpha = 0.04`); nothing is
#' retried when the initial budget is already at the `2000000` cap, and
#' `pmvnorm()` calls are not retried on non-tolerance failure statuses (such as
#' a non-positive-semidefinite correlation matrix; `qmvnorm()` retries below the
#' cap on any non-normal `qmvnorm()` status or invalid quantile). On a
#' critical-value retry, when both attempts complete normally with a finite
#' non-negative quantile, the larger quantile is kept (reducing far-tail
#' downward bias from `GenzBretz()`); if no finite non-negative quantile is
#' returned, the critical value falls back to the conservative Bonferroni value.
#' If any checked integration still fails to complete within tolerance (for the
#' critical value, when neither attempt meets tolerance), a single classed
#' warning of class `"fetwfe_mvtnorm_tolerance"` is signaled (which callers can
#' catch or muffle with `withCallingHandlers(..., fetwfe_mvtnorm_tolerance = ...)`,
#' and which becomes an error under `options(warn = 2)`). Below `alpha = 0.01`,
#' a family of a few dozen effects can take from seconds to minutes per call,
#' and small families can also trigger this warning at extreme tails such as
#' `alpha = 1e-4`. For `alpha` between `1e-4` and `0.001` on families of a few
#' dozen effects, the analytic band can still sit 0.5%--1% narrow with or
#' without a warning (and at `alpha = 1e-4` the warning can miss roughly half of
#' under-covering draws); at extreme tails such as `alpha = 1e-6`, bands can sit
#' roughly 2%--3% narrow with true family-wise error rate around double `alpha`.
#' `print()`, `summary()`, and `plot()` recompute the event-study band each time
#' they are called, and `simultaneousCIs(..., method = "bootstrap")` avoids
#' multivariate-normal integration. The critical value and adjusted p-values are
#' then kept within their exact bounds:
#' `[qnorm(1 - alpha/2), qnorm(1 - alpha/(2m))]` for the critical value, and
#' `[p, min(1, m * p)]` for each effect's adjusted p-value.
#' `mvtnorm` is an
#' `Imports` dependency (as of version 1.16.0, when simultaneous bands became
#' the default reported confidence interval; see the `ci_type` argument of
#' [fetwfe()]). The function uses it only when `K > 1` and the conservative
#' fallback does not apply (the `K = 1` and fallback paths bypass the
#' dependency), and retains a defensive `stop()` with an actionable message if
#' it is somehow unavailable (e.g., a corrupted install).
#'
#' **Determinism contract.** Under `method = "analytic"` (and under
#' `method = "bootstrap"` when an explicit `seed` is passed), the function is
#' deterministic in its inputs: the
#' same fit plus the same `family`, `alpha`, and `contrasts` always produces
#' the same critical value and adjusted p-values across calls. (Under
#' `method = "bootstrap"` with the default `seed = NULL`, each call draws from
#' and advances the caller's RNG; see `seed` above.) For `method = "analytic"`,
#' determinism is achieved
#' by wrapping the internal `mvtnorm` calls with a save/restore of the caller's
#' `.Random.seed` and applying a fixed internal `set.seed(1L)` before the
#' critical-value integration and again before each adjusted-p-value
#' integration (so adjusted p-values do not vary with `alpha`, and tied
#' standardized statistics receive identical adjusted p-values). On both
#' deterministic paths (`method = "analytic"`, or `method = "bootstrap"` with a
#' non-`NULL` `seed`), the function
#' does NOT mutate the caller's `.Random.seed` (the save/restore via
#' `on.exit()` leaves the caller's RNG state identical pre- and post-call),
#' matching `fetwfe()`'s internal cross-validation helper. Users do not need to
#' call `set.seed()` before `simultaneousCIs()`
#' to get reproducible results, and downstream RNG-using code observes no
#' perturbation.
#' @references
#' Chernozhukov, V., Chetverikov, D., & Kato, K. (2013). Gaussian
#'   Approximations and Multiplier Bootstrap for Maxima of Sums of
#'   High-Dimensional Random Vectors. \emph{The Annals of Statistics} 41(6),
#'   2786-2819.
#'
#' Faletto, G. (2025). Fused Extended Two-Way Fixed Effects for
#'   Difference-in-Differences with Staggered Adoptions. arXiv:2312.05985.
#'
#' Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous Inference in
#'   General Parametric Models. \emph{Biometrical Journal} 50(3), 346-363.
#' @seealso [eventStudy()] for the event-study accessor (which reports the
#'   `family = "event_study"` simultaneous band by default, or pointwise Wald
#'   intervals when `ci_type = "pointwise"`).
#' @examples
#' \donttest{
#'   coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
#'   sim <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   fit <- fetwfeWithSimulatedData(sim)
#'   sci <- simultaneousCIs(fit, family = "event_study", alpha = 0.05)
#'   print(sci)
#' }
#' @export
simultaneousCIs <- function(
	result,
	family = c("event_study", "cohort", "all_post_treatment", "custom"),
	alpha = NULL,
	contrasts = NULL,
	method = c("analytic", "bootstrap"),
	B = 1000L,
	seed = NULL,
	multiplier = c("rademacher", "mammen", "webb"),
	lambda_c = 1.0,
	riesz_max_iter = 5000L,
	riesz_tol = 1e-9,
	cv_time_budget = Inf
) {
	UseMethod("simultaneousCIs")
}

#' @export
simultaneousCIs.default <- function(result, ...) {
	.stop_unsupported_class(
		result,
		"simultaneousCIs",
		c("fetwfe", "etwfe", "betwfe", "twfeCovs")
	)
}

#' @export
simultaneousCIs.fetwfe <- function(
	result,
	family = c("event_study", "cohort", "all_post_treatment", "custom"),
	alpha = NULL,
	contrasts = NULL,
	method = c("analytic", "bootstrap"),
	B = 1000L,
	seed = NULL,
	multiplier = c("rademacher", "mammen", "webb"),
	lambda_c = 1.0,
	riesz_max_iter = 5000L,
	riesz_tol = 1e-9,
	cv_time_budget = Inf
) {
	contract <- .check_for_simultaneous_cis(result)
	family <- match.arg(family)
	.simultaneous_cis_impl(
		x = result,
		family = family,
		alpha = alpha,
		contrasts = contrasts,
		has_valid_ses = contract$has_valid_ses,
		method = match.arg(method),
		B = B,
		seed = seed,
		multiplier = match.arg(multiplier),
		lambda_c = lambda_c,
		riesz_max_iter = riesz_max_iter,
		riesz_tol = riesz_tol,
		cv_time_budget = cv_time_budget
	)
}

#' @method simultaneousCIs fetwfe_etwfe
#' @export
simultaneousCIs.fetwfe_etwfe <- simultaneousCIs.fetwfe

#' @method simultaneousCIs betwfe
#' @export
simultaneousCIs.betwfe <- simultaneousCIs.fetwfe

#' @note `twfeCovs` is documented as biased in its own roxygen header. The
#'   simultaneous CIs returned here are still mathematically well-defined on
#'   the `twfeCovs` CATT vector under the package's variance machinery, but the
#'   underlying point estimates are not unbiased. Prefer
#'   `simultaneousCIs.fetwfe` / `.fetwfe_etwfe` / `.betwfe` for inference. `twfeCovs`
#'   estimates a single pooled effect per cohort (no per-`(g, t)` cell or
#'   event-time structure), so only `family = "cohort"` and
#'   `family = "custom"` are defined for it; `"event_study"` and
#'   `"all_post_treatment"` raise an error.
#' @method simultaneousCIs twfeCovs
#' @export
simultaneousCIs.twfeCovs <- simultaneousCIs.fetwfe

# Analytic-path singular-Gram stop message (shared with tests; wording is
# pinned only by `grepl(..., fixed = TRUE)` in
# `test-singular-gram-call-site-policy-429.R` — `expect_identical()` against
# this symbol does not pin its wording). The caller appends the
# high-dimensional remedy, which depends on the estimator
# (`.highdim_band_remedy()`). Not for the bootstrap path, which has its own
# message in `R/simultaneous_bootstrap.R`.
.SINGULAR_GRAM_ANALYTIC_STOP_MSG <- paste0(
	"simultaneousCIs(): the Gram matrix on the selected support is not ",
	"invertible; the analytic method's assumptions are not satisfied."
)

#' @title Text of the high-dimensional post-selection-fallback warning
#' @description Builds the `"fetwfe_highdim_postselection_band"` warning text
#'   when a `p >= NT` call returns the fixed-`p` post-selection band. Remedy
#'   text comes from `.highdim_band_remedy()` (`R/utility.R`).
#' @details Three substrings are pinned by tests and must survive rewording:
#'   `no desparsified band` (on both branches), `unreliable`, and
#'   `method = "bootstrap"` (on the `fetwfe` branch). `caller` is a parameter
#'   rather than hardcoded because both `simultaneousCIs()` and `eventStudy()`
#'   reach this warning; new callers must pass their own name.
#' @param is_fetwfe Logical scalar; `inherits(x, "fetwfe")`.
#' @param caller Character scalar; public function prefix (e.g.
#'   `"simultaneousCIs()"`, `"eventStudy()"`).
#' @return Length-1 character warning message.
#' @keywords internal
#' @noRd
.highdim_postselection_band_message <- function(
	is_fetwfe,
	caller = "simultaneousCIs()"
) {
	lead <- if (isTRUE(is_fetwfe)) {
		paste0(
			caller,
			": the analytic route builds no desparsified band ",
			"for a high-dimensional (p >= NT) fit, "
		)
	} else {
		paste0(
			caller,
			": a non-fetwfe high-dimensional (p >= NT) fit ",
			"(e.g. betwfe()) has no desparsified band, "
		)
	}
	paste0(
		lead,
		"so the returned band is the post-selection fixed-p selected-support ",
		"band, centered on the bridge-shrunk estimate. Simulation (#308) shows ",
		"it substantially UNDER-COVERS in the p >= NT regime, even when the ",
		"selected support is low-dimensional (the bridge shrinkage biases the ",
		"band center toward zero and the post-selection standard error ",
		"understates variability); treat this result as unreliable. ",
		.highdim_band_remedy(is_fetwfe)
	)
}

#' @title Shared worker for simultaneousCIs()
#' @param x A validated fitted estimator object.
#' @param family Character (already `match.arg`-resolved).
#' @param alpha Numeric significance level, or `NULL` to inherit `x$alpha`.
#' @param contrasts `K x num_treats` contrast matrix for `family = "custom"`,
#'   else `NULL`.
#' @param has_valid_ses Logical; from `.check_for_simultaneous_cis()`.
#' @param method `"analytic"` (default) or `"bootstrap"`.
#' @param B Number of multiplier-bootstrap replicates. Validated only when
#'   `method = "bootstrap"`.
#' @param seed `NULL` or an integer seed for the bootstrap draws. Validated only
#'   when `method = "bootstrap"`.
#' @param multiplier `"rademacher"` (default), `"mammen"`, or `"webb"`.
#'   Validated only when `method = "bootstrap"`.
#' @param lambda_c,riesz_max_iter,riesz_tol Nodewise-solver controls, as in
#'   [simultaneousCIs()]. Always validated; used only by the bootstrap on a
#'   `p >= NT` `fetwfe` fit.
#' @param cv_time_budget Seconds allowed for the `lambda_c = "cv"`
#'   cross-validation, or `Inf`. Always validated; used only by the bootstrap on a
#'   `p >= NT` `fetwfe` fit with `lambda_c = "cv"`.
#' @param warn_degenerate_highdim Logical. When the selected treatment support is
#'   empty and `p >= NT`, `TRUE` warns and `FALSE` only sends a message. The
#'   bootstrap on a `fetwfe` fit does not take this path. Defaults to `TRUE` so
#'   new callers inherit the warning; `.fit_band_for_family()` passes `FALSE`.
#' @param warn_highdim_postselection Logical; whether to raise the
#'   `fetwfe_highdim_postselection_band` warning when a `p >= NT` call returns
#'   the post-selection fixed-`p` band. Defaults to `TRUE` so new callers
#'   inherit the warning; internal callers choose through
#'   `.fit_band_for_family()`.
#' @param warn_caller Public function name that prefixes the
#'   `fetwfe_highdim_postselection_band` warning. Other messages and errors in
#'   this function do not use it.
#' @return A `"simultaneous_cis"` object.
#' @keywords internal
#' @noRd
.simultaneous_cis_impl <- function(
	x,
	family,
	alpha,
	contrasts,
	has_valid_ses,
	method = "analytic",
	B = 1000L,
	seed = NULL,
	multiplier = "rademacher",
	lambda_c = 1.0,
	riesz_max_iter = 5000L,
	riesz_tol = 1e-9,
	cv_time_budget = Inf,
	warn_degenerate_highdim = TRUE,
	warn_highdim_postselection = TRUE,
	warn_caller = "simultaneousCIs()"
) {
	if (is.null(alpha)) {
		alpha <- x$alpha
	}
	.validate_alpha_arg(alpha, "simultaneousCIs")
	method <- match.arg(method, c("analytic", "bootstrap"))
	riesz_max_iter <- .validate_highdim_nodewise_args(
		lambda_c = lambda_c,
		riesz_max_iter = riesz_max_iter,
		riesz_tol = riesz_tol,
		cv_time_budget = cv_time_budget,
		fn_name = "simultaneousCIs"
	)
	if (method == "bootstrap") {
		B <- .validate_boot_args(B, seed, "simultaneousCIs")
		multiplier <- match.arg(multiplier, c("rademacher", "mammen", "webb"))
	}

	is_fetwfe <- inherits(x, "fetwfe")
	X_final <- x$internal$X_final
	y_final <- x$internal$y_final
	beta_hat <- x$beta_hat
	treat_inds <- x$treat_inds
	num_treats <- length(treat_inds)
	cohort_probs_overall <- x$cohort_probs_overall
	sig_eps_sq <- x$sig_eps_sq
	N <- x$N
	T_ <- x$T
	G <- x$G
	p <- x$p
	se_type <- if (is.null(x$se_type)) "default" else x$se_type
	is_indep <- isTRUE(x$indep_counts_used)
	tes <- beta_hat[treat_inds]
	# `.band_nondegenerate()`'s reference variance, `v_ref`.
	var_ref <- .bridge_response_scale(sig_eps_sq, y_final[seq_len(N * T_)])^2 /
		(N * T_)

	offs <- .resolve_cohort_offsets_and_first_inds(x, G = G, T = T_)
	cohort_offsets_int <- offs$cohort_offsets_int
	first_inds <- offs$first_inds

	# twfeCovs has one pooled effect per cohort (no per-(g, t) cells), so only
	# "cohort" and "custom" are defined and `first_inds` is `1:G`.
	if (inherits(x, "twfeCovs")) {
		if (!family %in% c("cohort", "custom")) {
			stop(
				"simultaneousCIs(): family = '",
				family,
				"' is not defined for a twfeCovs object, which estimates a ",
				"single pooled effect per cohort (no per-(g, t) cell or ",
				"event-time structure). Use family = 'cohort' or ",
				"family = 'custom'.",
				call. = FALSE
			)
		}
		first_inds <- seq_len(G)
	}

	psi_tes_mat <- .build_psi_tes_for_family(
		family = family,
		contrasts = contrasts,
		G = G,
		T = T_,
		num_treats = num_treats,
		cohort_offsets_int = cohort_offsets_int,
		first_inds = first_inds,
		cohort_probs_overall = cohort_probs_overall
	)
	K <- nrow(psi_tes_mat)
	# `.band_nondegenerate()`'s `w2`.
	w2 <- rowSums(psi_tes_mat^2)
	estimates <- as.numeric(psi_tes_mat %*% tes)

	pointwise_crit <- stats::qnorm(1 - alpha / 2)
	bonferroni_crit <- stats::qnorm(1 - alpha / (2 * K))
	effect_labels <- .effect_labels_for_family(
		family = family,
		K = K,
		G = G,
		T = T_,
		cohort_offsets_int = cohort_offsets_int,
		cohort_labels = offs$cohort_labels
	)

	# Allow `calc_ses = FALSE` only for the Omega-free high-dim fetwfe
	# bootstrap path (builds its empirical per-unit IF without GLS/Omega).
	proceed_omega_free_highdim <- !isTRUE(has_valid_ses) &&
		is_fetwfe &&
		identical(method, "bootstrap") &&
		(p >= N * T_)
	if (!isTRUE(has_valid_ses) && !proceed_omega_free_highdim) {
		remedy <- if (p >= N * T_) {
			.highdim_band_remedy(is_fetwfe)
		} else {
			paste0(
				"For a `gls = FALSE` fit, re-fit with `gls = TRUE`. For a fetwfe or ",
				"betwfe fit made with q = 1, re-fit with q < 1 (a fetwfe fit also ",
				"with `gls = TRUE`). For a fit that warned that the Gram matrix of ",
				"its selected features is not invertible, no band exists until the ",
				"selected design satisfies the rank condition."
			)
		}
		stop(
			"simultaneousCIs(): the fitted object was constructed with ",
			"calc_ses = FALSE; the requested band is not available. ",
			remedy,
			call. = FALSE
		)
	}

	sup <- .resolve_selected_support(
		x,
		treat_inds = treat_inds,
		num_treats = num_treats,
		first_inds = first_inds,
		G = G,
		beta_hat = beta_hat,
		tes = tes
	)
	sel_feat_inds <- sup$sel_feat_inds
	sel_treat_inds_shifted <- sup$sel_treat_inds_shifted
	theta_sel <- sup$theta_sel
	d_inv_treat_sel <- sup$d_inv_treat_sel

	# All-zero selected support returns a degenerate band, EXCEPT high-dim
	# fetwfe bootstrap: its desparsified center refits q = 1 on the full design
	# and is generally non-zero.
	highdim_fetwfe_bootstrap <- is_fetwfe &&
		identical(method, "bootstrap") &&
		(p >= N * T_)
	if (length(sel_treat_inds_shifted) == 0L && !highdim_fetwfe_bootstrap) {
		if (p >= N * T_ && isTRUE(warn_degenerate_highdim)) {
			warning(
				"simultaneousCIs(): the bridge penalty zeroed out every treatment ",
				"effect, so the returned band is degenerate (all zero). In the ",
				"high-dimensional (p >= NT) regime bridge selection is NOT ",
				"consistent, so this does NOT imply the effects are zero, and the ",
				"debiased high-dimensional band center is bypassed (#304); treat ",
				"this result as unreliable.",
				call. = FALSE
			)
		} else {
			message(
				"simultaneousCIs(): the bridge penalty zeroed out every treatment ",
				"effect; estimates and standard errors are all zero."
			)
		}
		ses <- rep(0, K)
		ci <- data.frame(
			effect = effect_labels,
			estimate = estimates,
			simultaneous_ci_low = estimates,
			simultaneous_ci_high = estimates,
			pointwise_ci_low = estimates,
			pointwise_ci_high = estimates,
			stringsAsFactors = FALSE
		)
		extras <- if (identical(method, "bootstrap")) {
			list(
				method = "bootstrap",
				B = B,
				seed = seed,
				multiplier = multiplier,
				regime = "fixed-p"
			)
		} else {
			list()
		}
		return(.assemble_simultaneous_cis_result(
			ci = ci,
			adjusted_p_values = rep(NA_real_, K),
			critical_value = pointwise_crit,
			pointwise_critical_value = pointwise_crit,
			bonferroni_critical_value = bonferroni_crit,
			family = family,
			alpha = alpha,
			K = K,
			extras = extras
		))
	}

	# Placement is load-bearing: after the degenerate early-exit (avoid double
	# warning) and before analytic Sigma assembly (warn even if singular-Gram
	# stop fires below). Must stay a classed warningCondition so
	# `.event_study_quiet()` can muffle it by class.
	if (
		p >= N * T_ &&
			!highdim_fetwfe_bootstrap &&
			isTRUE(warn_highdim_postselection)
	) {
		warning(warningCondition(
			.highdim_postselection_band_message(is_fetwfe, warn_caller),
			class = "fetwfe_highdim_postselection_band",
			call = NULL
		))
	}

	# Empty `sel_treat_inds_shifted` is reachable only on the high-dim
	# bootstrap fall-through (which uses full-design `targets`, not `Psi`);
	# K x 0 placeholder avoids `m %*% NULL`.
	Psi <- if (length(sel_treat_inds_shifted) == 0L) {
		matrix(0, nrow = K, ncol = 0L)
	} else {
		t(psi_tes_mat %*% d_inv_treat_sel)
	}

	# Runs before `getGramInv()` so singular high-dim Gram is reachable.
	if (identical(method, "bootstrap")) {
		boot_opts <- list(
			alpha = alpha,
			B = B,
			seed = seed,
			multiplier = multiplier,
			lambda_c = lambda_c,
			riesz_max_iter = riesz_max_iter,
			riesz_tol = riesz_tol,
			cv_time_budget = cv_time_budget
		)
		fit_ctx <- list(
			X_final = X_final,
			y_final = y_final,
			N = N,
			T = T_,
			G = G,
			treat_inds = treat_inds,
			sel_feat_inds = sel_feat_inds,
			sel_treat_inds_shifted = sel_treat_inds_shifted,
			theta_sel = theta_sel,
			cohort_probs_overall = cohort_probs_overall,
			var_ref = var_ref,
			X_ints = x$internal$X_ints,
			treat_int_inds = x$treat_int_inds,
			beta_hat = x$beta_hat,
			sig_eps_sq = x$sig_eps_sq,
			sig_eps_c_sq = x$sig_eps_c_sq
		)
		family_spec <- list(
			family = family,
			K = K,
			Psi = Psi,
			estimates = estimates,
			effect_labels = effect_labels,
			pointwise_crit = pointwise_crit,
			bonferroni_crit = bonferroni_crit,
			w2 = w2
		)
		return(.simultaneous_cis_bootstrap_dispatch(
			x = x,
			highdim_fetwfe_bootstrap = highdim_fetwfe_bootstrap,
			boot_opts = boot_opts,
			fit_ctx = fit_ctx,
			family_spec = family_spec,
			psi_tes_mat = psi_tes_mat,
			first_inds = first_inds,
			cohort_offsets_int = cohort_offsets_int,
			d_inv_treat_sel = d_inv_treat_sel
		))
	}

	# Unlike `eventStudy()`/`cohortTimeATTs()`, `simultaneousCIs()` stops on a
	# singular selected-support Gram.
	gs <- .recompute_gram_and_sandwich(
		X_final = X_final,
		y_final = y_final,
		N = N,
		T = T_,
		treat_inds = treat_inds,
		num_treats = num_treats,
		sel_feat_inds = sel_feat_inds,
		sel_treat_inds_shifted = sel_treat_inds_shifted,
		se_type = se_type,
		on_singular = "stop",
		stop_message = paste0(
			.SINGULAR_GRAM_ANALYTIC_STOP_MSG,
			" For a high-dimensional (p >= NT) design: ",
			.highdim_band_remedy(is_fetwfe)
		)
	)
	gram_inv <- gs$gram_inv
	sandwich_full <- gs$sandwich_full
	treat_block_mask <- gs$treat_block_mask

	Sigma_1 <- .assemble_joint_cov_var1(
		Psi = Psi,
		gram_inv = gram_inv,
		sig_eps_sq = sig_eps_sq,
		N = N,
		T = T_,
		se_type = se_type,
		sandwich_full = sandwich_full,
		treat_block_mask = treat_block_mask
	)
	Sigma_3 <- crossprod(.fit_mean_if(x, sel_feat_inds) %*% Psi)

	J_list <- .build_j_list_for_family(
		family = family,
		K = K,
		G = G,
		T = T_,
		cohort_offsets_int = cohort_offsets_int,
		first_inds = first_inds,
		cohort_probs_overall = cohort_probs_overall,
		d_inv_treat_sel = d_inv_treat_sel
	)
	Sigma_pi_hat <- .multinomial_cov(cohort_probs_overall[1:G])
	Sigma_2 <- .assemble_joint_cov_var2(
		J_list = J_list,
		theta_sel = theta_sel,
		Sigma_pi_hat = Sigma_pi_hat,
		N = N,
		T = T_
	)

	stage11 <- if (is_indep || !identical(se_type, "conservative")) {
		.simultaneous_cis_analytic_gaussian(
			Sigma_1 = Sigma_1,
			Sigma_2 = Sigma_2,
			Sigma_3 = Sigma_3,
			estimates = estimates,
			K = K,
			alpha = alpha,
			pointwise_crit = pointwise_crit,
			var_ref = var_ref,
			w2 = w2
		)
	} else {
		.simultaneous_cis_analytic_conservative(
			Sigma_1 = Sigma_1,
			Sigma_2 = Sigma_2,
			Sigma_3 = Sigma_3,
			estimates = estimates,
			K = K,
			pointwise_crit = pointwise_crit,
			bonferroni_crit = bonferroni_crit,
			var_ref = var_ref,
			w2 = w2
		)
	}
	ses <- stage11$ses
	crit <- stage11$crit
	adjusted_p_values <- stage11$adjusted_p_values

	ci <- data.frame(
		effect = effect_labels,
		estimate = estimates,
		simultaneous_ci_low = estimates - crit * ses,
		simultaneous_ci_high = estimates + crit * ses,
		pointwise_ci_low = estimates - pointwise_crit * ses,
		pointwise_ci_high = estimates + pointwise_crit * ses,
		stringsAsFactors = FALSE
	)

	.assemble_simultaneous_cis_result(
		ci = ci,
		adjusted_p_values = adjusted_p_values,
		critical_value = crit,
		pointwise_critical_value = pointwise_crit,
		bonferroni_critical_value = bonferroni_crit,
		family = family,
		alpha = alpha,
		K = K
	)
}

#' @title Analytic tight Gaussian band calculation
#' @description Tight Gaussian branch (`default` / `cluster` / `indep_counts`):
#'   combines `Sigma_1 + Sigma_2 + Sigma_3` and computes per-effect SEs, max-T
#'   critical value (`mvtnorm::qmvnorm()`), and single-step adjusted p-values.
#' @param Sigma_1,Sigma_2,Sigma_3 `K x K` covariance blocks from
#'   `.assemble_joint_cov_var1()`, `.assemble_joint_cov_var2()` and
#'   `.fit_mean_if()`.
#' @param estimates Numeric vector of length `K`.
#' @param K Positive integer; number of effects.
#' @param alpha Numeric significance level in `(0, 1)`.
#' @param pointwise_crit Numeric scalar `qnorm(1 - alpha / 2)`.
#' @param var_ref,w2 Passed to `.band_nondegenerate()`.
#' @return Named list `list(ses, crit, adjusted_p_values)`.
#' @keywords internal
#' @noRd
.simultaneous_cis_analytic_gaussian <- function(
	Sigma_1,
	Sigma_2,
	estimates,
	K,
	alpha,
	pointwise_crit,
	var_ref,
	w2,
	Sigma_3 = matrix(0, K, K)
) {
	Sigma <- Sigma_1 + Sigma_2
	# Guards the model-based path, where `.assemble_joint_cov_var1()` does not
	# floor its diagonal; label `"simultaneous_cis_impl/Sigma"` is pinned.
	# `Sigma_3` enters after the floor, since it could hide a negative variance.
	v12 <- .floor_variance_diag(
		diag(Sigma),
		"simultaneous_cis_impl/Sigma",
		remedy = .SIMULTANEOUS_BAND_REMEDY_MSG
	)
	Sigma[v12 == 0, ] <- 0
	Sigma[, v12 == 0] <- 0
	Sigma <- Sigma + Sigma_3
	ses <- sqrt(diag(Sigma))

	# Exclude degenerate effects before `cov2cor()` (requires positive diag).
	nondeg <- .band_nondegenerate(diag(Sigma), var_ref, w2)
	if (sum(nondeg) <= 1L) {
		crit <- pointwise_crit
		adjusted_p_values <- rep(NA_real_, K)
		nd_one <- which(nondeg)
		if (length(nd_one) == 1L) {
			adjusted_p_values[nd_one] <- .compute_p_values(
				estimates[nd_one],
				ses[nd_one]
			)
		}
	} else {
		Sigma_nd <- Sigma[nondeg, nondeg, drop = FALSE]
		Sigma_nd <- 0.5 * (Sigma_nd + t(Sigma_nd))
		rho <- tryCatch(
			stats::cov2cor(Sigma_nd),
			error = function(e) {
				stop(
					"simultaneousCIs(): could not convert the joint ",
					"covariance to a correlation matrix (possibly rank-",
					"deficient). Original error: ",
					conditionMessage(e),
					call. = FALSE
				)
			}
		)
		if (any(!is.finite(rho)) || any(abs(rho) > 1 + 1e-8)) {
			stop(
				"simultaneousCIs(): the joint covariance produced an ",
				"invalid correlation matrix; this is likely a rank-",
				"deficiency or numerical-stability issue.",
				call. = FALSE
			)
		}
		# Symmetrize after cov2cor() and clamp in place (preserving matrix
		# dim/dimnames) to clean rounding overshoot in (1, 1 + 1e-8] (#668).
		rho <- 0.5 * (rho + t(rho))
		rho[] <- pmax(-1, pmin(1, rho))
		diag(rho) <- 1
		if (!requireNamespace("mvtnorm", quietly = TRUE)) {
			stop(
				"simultaneousCIs(): the `mvtnorm` package is required for ",
				"K > 1. Install it with `install.packages(\"mvtnorm\")`.",
				call. = FALSE
			)
		}
		# Theorem 6.4(c') tight Gaussianity (Faletto 2025); max-T quantile
		# over `cov2cor(Sigma_nd)` (Hothorn, Bretz, Westfall 2008).
		m_nd <- sum(nondeg)
		maxpts <- .mvtnorm_maxpts(m_nd)
		crit_abseps <- .mvtnorm_crit_abseps(alpha, m_nd)
		crit_maxpts <- if (m_nd < 8L && crit_abseps < 1e-3) {
			.mvtnorm_retry_maxpts(maxpts)
		} else {
			maxpts
		}
		rng_out <- .with_preserved_rng(1L, {
			crit_out <- .mvtnorm_qmvnorm_with_retry(
				alpha = alpha,
				corr = rho,
				maxpts = crit_maxpts,
				abseps = crit_abseps
			)
			pval_out <- .maxt_adjusted_p_nd_core(
				estimates,
				ses,
				nondeg,
				rho
			)
			list(
				crit = crit_out$crit,
				adjusted_p_values = pval_out$adjusted_p_values,
				crit_diag = crit_out$crit_diag,
				pval_diag = pval_out
			)
		})
		if (
			isTRUE(rng_out$crit_diag$missed) ||
				rng_out$pval_diag$n_missed > 0L
		) {
			.warn_mvtnorm_tolerance(
				rng_out$crit_diag,
				rng_out$pval_diag,
				m_nd
			)
		}
		# Clamp to exact [pointwise, Bonferroni(m_nd)] bounds (dual of
		# `.maxt_adjusted_p_nd_core()`); fall back to Bonferroni if non-finite or
		# negative so the band never becomes NA or anti-conservative.
		bonferroni_crit_nd <- stats::qnorm(1 - alpha / (2 * m_nd))
		raw_crit <- rng_out$crit
		crit <- if (
			is.numeric(raw_crit) &&
				length(raw_crit) == 1L &&
				is.finite(raw_crit) &&
				raw_crit >= 0
		) {
			min(bonferroni_crit_nd, max(pointwise_crit, raw_crit))
		} else {
			bonferroni_crit_nd
		}
		adjusted_p_values <- rng_out$adjusted_p_values
	}

	list(
		ses = ses,
		crit = crit,
		adjusted_p_values = adjusted_p_values
	)
}

#' @title Analytic conservative Cauchy-Schwarz Bonferroni fallback
#' @inheritParams .simultaneous_cis_analytic_gaussian
#' @param bonferroni_crit Numeric scalar `qnorm(1 - alpha / (2 * K))`.
#' @return Named list with the same shape as
#'   `.simultaneous_cis_analytic_gaussian()`.
#' @keywords internal
#' @noRd
.simultaneous_cis_analytic_conservative <- function(
	Sigma_1,
	Sigma_2,
	estimates,
	K,
	pointwise_crit,
	bonferroni_crit,
	var_ref,
	w2,
	Sigma_3 = matrix(0, K, K)
) {
	# Model-based `Sigma_1` is not pre-floored; label `"simultaneous_cis_impl/Sigma_1"`
	# is pinned.
	v1 <- .floor_variance_diag(
		diag(Sigma_1),
		"simultaneous_cis_impl/Sigma_1",
		remedy = .SIMULTANEOUS_BAND_REMEDY_MSG
	) +
		diag(Sigma_3)
	# Bare `pmax()` is defense in depth (`.assemble_joint_cov_var2()` already
	# floors its diagonal); removing that upstream floor would silently absorb
	# negatives here.
	v2 <- pmax(diag(Sigma_2), 0)
	ses <- .cauchy_schwarz_se(v1, v2)
	crit <- if (K == 1L) pointwise_crit else bonferroni_crit
	pw_cons <- ifelse(
		.band_nondegenerate(ses^2, var_ref, w2),
		.compute_p_values(estimates, ses),
		NA_real_
	)
	adjusted_p_values <- pmin(1, K * pw_cons)
	message(
		"simultaneousCIs(): under se_type = 'conservative' the Cauchy-",
		"Schwarz upper bound does not extend to a joint K x K covariance ",
		"matrix; falling back to Bonferroni-corrected pointwise CIs. To ",
		"use the tight simultaneous critical value, re-fit with the ",
		"default se_type (which uses the tight additive variance for ",
		"sample-proportion cohort weights)."
	)

	list(
		ses = ses,
		crit = crit,
		adjusted_p_values = adjusted_p_values
	)
}

.MVTNORM_BASE_MAXPTS <- 25000L
.MVTNORM_MAXPTS_CAP <- 2000000L

#' @title Scaled `GenzBretz()` integration-point budget
#' @description Computes the initial `maxpts` passed to `mvtnorm::GenzBretz()`
#'   for a non-degenerate family of size `m`. See "Numerical integration" in
#'   [simultaneousCIs()].
#' @param m Positive integer; number of non-degenerate effects.
#' @return Integer scalar `maxpts`.
#' @keywords internal
#' @noRd
.mvtnorm_maxpts <- function(m) {
	as.integer(min(
		as.numeric(.MVTNORM_BASE_MAXPTS) * as.numeric(m),
		as.numeric(.MVTNORM_MAXPTS_CAP)
	))
}

#' @title Retry `GenzBretz()` integration-point budget
#' @description Scales `maxpts` for the single retry when a `mvtnorm` call
#'   misses tolerance. See "Numerical integration" in [simultaneousCIs()].
#' @param maxpts Positive integer; initial `maxpts` budget.
#' @return Integer scalar `maxpts` for the retry.
#' @keywords internal
#' @noRd
.mvtnorm_retry_maxpts <- function(maxpts) {
	as.integer(min(4 * as.numeric(maxpts), as.numeric(.MVTNORM_MAXPTS_CAP)))
}

#' @title Absolute error tolerance for `mvtnorm::qmvnorm()`
#' @description Computes `abseps` for the critical-value integration at level
#'   `alpha` and non-degenerate family size `m`. See "Numerical integration" in
#'   [simultaneousCIs()].
#' @param alpha Numeric scalar in `(0, 1)`; significance level.
#' @inheritParams .mvtnorm_maxpts
#' @return Numeric scalar `abseps`.
#' @keywords internal
#' @noRd
.mvtnorm_crit_abseps <- function(alpha, m) {
	if (m < 8L) {
		min(1e-3, alpha / 40)
	} else {
		min(1e-3, alpha / 10)
	}
}

#' @title Adaptive absolute error tolerance for `mvtnorm::pmvnorm()`
#' @description Computes `abseps` for one adjusted p-value evaluation given its
#'   pointwise p-value `pw_j` and family size `m`. See "Numerical integration"
#'   in [simultaneousCIs()].
#' @param pw_j Numeric scalar; the effect's pointwise p-value.
#' @inheritParams .mvtnorm_maxpts
#' @return Numeric scalar `abseps`.
#' @keywords internal
#' @noRd
.mvtnorm_pval_abseps <- function(pw_j, m) {
	if (is.finite(pw_j)) {
		min(1e-3, max(1e-4, m * pw_j / 10))
	} else {
		1e-3
	}
}

#' @title Check `mvtnorm::pmvnorm()` completion status
#' @description Returns `TRUE` when `attr(prob, "msg")` indicates normal
#'   completion (including zero-width intervals and the univariate shortcut).
#' @param prob Object returned by `mvtnorm::pmvnorm()`.
#' @return Logical scalar.
#' @keywords internal
#' @noRd
.mvtnorm_pmvnorm_ok <- function(prob) {
	msg <- attr(prob, "msg")
	is.character(msg) &&
		length(msg) == 1L &&
		msg %in%
			c("Normal Completion", "lower == upper", "univariate: using pnorm")
}

#' @title Check whether a `mvtnorm::pmvnorm()` failure is retryable
#' @description Returns `TRUE` only when `attr(prob, "msg")` reports exhausted
#'   points (`"Completion with error > abseps"`).
#' @inheritParams .mvtnorm_pmvnorm_ok
#' @return Logical scalar.
#' @keywords internal
#' @noRd
.mvtnorm_pmvnorm_retryable <- function(prob) {
	identical(attr(prob, "msg"), "Completion with error > abseps")
}

#' @title Check `mvtnorm::qmvnorm()` completion status
#' @description Returns `TRUE` when `attr(qmv, "message")` is `"Normal
#'   Completion"` or absent (`NULL`).
#' @param qmv Object returned by `mvtnorm::qmvnorm()`.
#' @return Logical scalar.
#' @keywords internal
#' @noRd
.mvtnorm_qmvnorm_ok <- function(qmv) {
	msg <- attr(qmv, "message")
	is.null(msg) || identical(msg, "Normal Completion")
}

#' @title Call `mvtnorm::qmvnorm()` with post-check and a single retry
#' @description Evaluates `mvtnorm::qmvnorm()` with `GenzBretz(maxpts, abseps)`,
#'   verifies the returned quantile via `mvtnorm::pmvnorm()`, and retries once
#'   below the `maxpts` cap per "Numerical integration" in [simultaneousCIs()].
#' @inheritParams .mvtnorm_crit_abseps
#' @param corr Correlation matrix passed to `mvtnorm::qmvnorm()`.
#' @param maxpts Integer scalar `maxpts` budget.
#' @param abseps Numeric scalar absolute error tolerance.
#' @return A list with elements `crit` and `crit_diag` (`missed`, `retried`,
#'   `dev`, `dev_tol`, `error`, `abseps`, `msg`).
#' @keywords internal
#' @noRd
.mvtnorm_qmvnorm_with_retry <- function(alpha, corr, maxpts, abseps) {
	m_nd <- nrow(corr)
	# Two GenzBretz calls (qmvnorm + post-check pmvnorm) can nominally differ
	# from (1 - alpha) by up to 2 * abseps = 2 * min(1e-3, alpha / 10) for
	# m >= 8 by the triangle inequality even on Normal Completion; using the
	# same tolerance for m < 8 (abseps = alpha / 40) is empirical.
	dev_tol <- 2 * min(1e-3, alpha / 10)
	eval_attempt <- function(mp) {
		qmv <- mvtnorm::qmvnorm(
			p = 1 - alpha,
			corr = corr,
			tail = "both.tails",
			algorithm = mvtnorm::GenzBretz(maxpts = mp, abseps = abseps)
		)
		q_val <- qmv$quantile
		q_valid <- is.numeric(q_val) &&
			length(q_val) == 1L &&
			is.finite(q_val) &&
			q_val >= 0
		qmv_msg_ok <- .mvtnorm_qmvnorm_ok(qmv)
		qmv_ok <- qmv_msg_ok && q_valid
		chk <- if (qmv_ok) {
			mvtnorm::pmvnorm(
				lower = rep(-q_val, m_nd),
				upper = rep(q_val, m_nd),
				corr = corr,
				algorithm = mvtnorm::GenzBretz(maxpts = mp, abseps = abseps)
			)
		} else {
			NULL
		}
		chk_ok <- if (!is.null(chk)) {
			.mvtnorm_pmvnorm_ok(chk)
		} else {
			FALSE
		}
		chk_val <- if (!is.null(chk)) as.numeric(chk) else NA_real_
		dev <- if (
			!is.null(chk) &&
				is.numeric(chk_val) &&
				length(chk_val) == 1L &&
				is.finite(chk_val)
		) {
			abs(chk_val - (1 - alpha))
		} else {
			NA_real_
		}
		dev_ok <- is.finite(dev) && dev <= dev_tol
		list(
			qmv = qmv,
			q_val = q_val,
			q_valid = q_valid,
			qmv_msg_ok = qmv_msg_ok,
			qmv_ok = qmv_ok,
			chk = chk,
			chk_ok = chk_ok,
			dev = dev,
			dev_ok = dev_ok,
			ok = qmv_ok && chk_ok && dev_ok
		)
	}

	a1 <- eval_attempt(maxpts)
	a2 <- NULL
	best <- a1
	retried <- FALSE
	retry_maxpts <- .mvtnorm_retry_maxpts(maxpts)
	need_retry <- !a1$ok &&
		(!a1$qmv_ok ||
			.mvtnorm_pmvnorm_retryable(a1$chk) ||
			(a1$chk_ok && !a1$dev_ok))
	if (need_retry && retry_maxpts > maxpts) {
		retried <- TRUE
		a2 <- eval_attempt(retry_maxpts)
		if (a1$qmv_ok && a2$qmv_ok) {
			best <- if (a2$q_val >= a1$q_val) a2 else a1
		} else if (a2$qmv_ok) {
			best <- a2
		} else if (a1$qmv_ok) {
			best <- a1
		} else {
			best <- a2
		}
	}

	crit_diag <- list(
		missed = !best$ok && !(retried && isTRUE(a2$ok)),
		retried = retried,
		dev = if (best$qmv_ok && is.finite(best$dev)) best$dev else NA_real_,
		dev_tol = dev_tol,
		error = if (best$qmv_ok && !best$chk_ok && !is.null(best$chk)) {
			attr(best$chk, "error")
		} else {
			NA_real_
		},
		abseps = abseps,
		msg = if (!best$qmv_msg_ok) {
			attr(best$qmv, "message")
		} else if (!best$q_valid) {
			"non-finite or negative quantile"
		} else if (!is.null(best$chk)) {
			attr(best$chk, "msg")
		} else {
			NA_character_
		}
	)
	list(crit = best$q_val, crit_diag = crit_diag)
}

#' @title Call `mvtnorm::pmvnorm()` with a single retry on tolerance miss
#' @description Evaluates `mvtnorm::pmvnorm()` with `GenzBretz(maxpts, abseps)`,
#'   retrying once at `.mvtnorm_retry_maxpts(maxpts)` when the result is
#'   retryable and `maxpts` is below the cap.
#' @param lower Numeric vector of lower integration limits.
#' @param upper Numeric vector of upper integration limits.
#' @param corr Correlation matrix passed to `mvtnorm::pmvnorm()`.
#' @param maxpts Integer scalar `maxpts` budget.
#' @param abseps Numeric scalar absolute error tolerance.
#' @return A list with elements `prob`, `ok`, `retried`, `error`, `msg`, and
#'   `abseps`.
#' @keywords internal
#' @noRd
.mvtnorm_pmvnorm_with_retry <- function(lower, upper, corr, maxpts, abseps) {
	prob <- mvtnorm::pmvnorm(
		lower = lower,
		upper = upper,
		corr = corr,
		algorithm = mvtnorm::GenzBretz(maxpts = maxpts, abseps = abseps)
	)
	retried <- FALSE
	if (!.mvtnorm_pmvnorm_ok(prob) && .mvtnorm_pmvnorm_retryable(prob)) {
		retry_maxpts <- .mvtnorm_retry_maxpts(maxpts)
		if (retry_maxpts > maxpts) {
			retried <- TRUE
			prob <- mvtnorm::pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = mvtnorm::GenzBretz(
					maxpts = retry_maxpts,
					abseps = abseps
				)
			)
		}
	}
	list(
		prob = prob,
		ok = .mvtnorm_pmvnorm_ok(prob),
		retried = retried,
		error = attr(prob, "error"),
		msg = attr(prob, "msg"),
		abseps = abseps
	)
}

#' @title Signal a classed warning when `mvtnorm` integration misses tolerance
#' @description Emits at most one `fetwfe_mvtnorm_tolerance` warning per
#'   analytic band calculation summarizing missed critical-value and/or
#'   adjusted-p-value integrations.
#' @param crit_diag List with `missed`, and when missed, `retried`, `dev`,
#'   `dev_tol`, `error`, `abseps`, and `msg`.
#' @param pval_diag Diagnostic list returned by `.maxt_adjusted_p_nd_core()`.
#' @inheritParams .mvtnorm_maxpts
#' @return `invisible(NULL)`.
#' @keywords internal
#' @noRd
.warn_mvtnorm_tolerance <- function(crit_diag, pval_diag, m) {
	crit_missed <- isTRUE(crit_diag$missed)
	n_pval_missed <- if (is.null(pval_diag$n_missed)) {
		0L
	} else {
		as.integer(pval_diag$n_missed)
	}
	if (!crit_missed && n_pval_missed <= 0L) {
		return(invisible(NULL))
	}

	parts <- character(0)
	if (crit_missed) {
		crit_abseps <- crit_diag$abseps
		crit_dev <- crit_diag$dev
		crit_dev_tol <- if (
			is.numeric(crit_diag$dev_tol) &&
				length(crit_diag$dev_tol) == 1L &&
				is.finite(crit_diag$dev_tol)
		) {
			crit_diag$dev_tol
		} else {
			crit_abseps
		}
		crit_tol_msg <- identical(
			crit_diag$msg,
			"Completion with error > abseps"
		)
		crit_ok_msg <- .mvtnorm_pmvnorm_ok(structure(0, msg = crit_diag$msg))
		if (
			(crit_ok_msg || crit_tol_msg) &&
				is.numeric(crit_dev) &&
				length(crit_dev) == 1L &&
				is.finite(crit_dev) &&
				is.numeric(crit_dev_tol) &&
				length(crit_dev_tol) == 1L &&
				is.finite(crit_dev_tol) &&
				crit_dev > crit_dev_tol
		) {
			parts <- c(
				parts,
				sprintf(
					"the critical value (tail-probability deviation %.2e > tolerance %.2e)",
					crit_dev,
					crit_dev_tol
				)
			)
		} else if (
			crit_tol_msg &&
				is.numeric(crit_diag$error) &&
				length(crit_diag$error) == 1L &&
				is.finite(crit_diag$error)
		) {
			parts <- c(
				parts,
				sprintf(
					"the critical value (estimated error %.2e > abseps %.2e)",
					crit_diag$error,
					crit_abseps
				)
			)
		} else {
			status_txt <- if (
				is.character(crit_diag$msg) &&
					length(crit_diag$msg) == 1L &&
					!is.na(crit_diag$msg) &&
					nzchar(crit_diag$msg)
			) {
				crit_diag$msg
			} else {
				"unknown"
			}
			parts <- c(
				parts,
				sprintf("the critical value (status: %s)", status_txt)
			)
		}
	}

	if (n_pval_missed > 0L) {
		n_tol <- if (is.null(pval_diag$n_tol_missed)) {
			0L
		} else {
			as.integer(pval_diag$n_tol_missed)
		}
		n_other <- if (is.null(pval_diag$n_other_missed)) {
			0L
		} else {
			as.integer(pval_diag$n_other_missed)
		}
		detail_parts <- character(0)
		if (
			n_tol > 0L &&
				is.numeric(pval_diag$max_error) &&
				length(pval_diag$max_error) == 1L &&
				is.finite(pval_diag$max_error)
		) {
			detail_parts <- c(
				detail_parts,
				sprintf(
					"estimated error %.2e > abseps %.2e",
					pval_diag$max_error,
					pval_diag$worst_abseps
				)
			)
		}
		if (n_other > 0L) {
			other_txt <- if (
				is.character(pval_diag$other_msg) &&
					length(pval_diag$other_msg) == 1L &&
					!is.na(pval_diag$other_msg) &&
					nzchar(pval_diag$other_msg)
			) {
				pval_diag$other_msg
			} else {
				"unknown"
			}
			detail_parts <- c(detail_parts, sprintf("status: %s", other_txt))
		}
		if (length(detail_parts) == 0L) {
			detail_parts <- "status: unknown"
		}
		parts <- c(
			parts,
			sprintf(
				"%d of %d adjusted p-values (%s)",
				n_pval_missed,
				as.integer(m),
				paste(detail_parts, collapse = "; ")
			)
		)
	}

	any_retried <- (crit_missed && isTRUE(crit_diag$retried)) ||
		(n_pval_missed > 0L && isTRUE(pval_diag$any_retried))
	retry_phrase <- if (any_retried) " after retry" else ""

	msg <- paste0(
		"Analytic max-T multivariate-normal integration did not meet ",
		"tolerance",
		retry_phrase,
		" for ",
		paste(parts, collapse = " and "),
		". Returned values remain clamped to their exact pointwise and ",
		"Bonferroni bounds; for large families or very small alpha, ",
		"simultaneousCIs(..., method = \"bootstrap\") avoids ",
		"multivariate-normal integration."
	)
	warning(warningCondition(
		msg,
		class = "fetwfe_mvtnorm_tolerance",
		call = NULL
	))
	invisible(NULL)
}

#' @title Core single-step max-T adjusted p-values with integration diagnostics
#' @description Computes `1 - P(max_j |Z_j| <= |z_k|)` for `Z ~ N(0, rho)`
#'   (Hothorn, Bretz & Westfall 2008), clamped to `[p_k, min(1, m * p_k)]`
#'   (exact bounds absorbing QMC error and `1 - pmvnorm()` cancellation at
#'   large `|z_k|`).
#' @param estimates,ses Numeric vectors of length `K`.
#' @param nondeg Logical length `K` (`sum(nondeg) >= 2`).
#' @param rho Correlation matrix `cov2cor(Sigma[nondeg, nondeg])`.
#' @return List with `adjusted_p_values`, `n_missed`, `n_tol_missed`,
#'   `max_error`, `worst_abseps`, `n_other_missed`, `other_msg`, `any_retried`.
#' @details Must run inside the caller's `.Random.seed` save/restore region
#'   (resets `set.seed(1L)` per effect).
#' @keywords internal
#' @noRd
.maxt_adjusted_p_nd_core <- function(estimates, ses, nondeg, rho) {
	K <- length(estimates)
	adj <- rep(NA_real_, K)
	nd_idx <- which(nondeg)
	m <- length(nd_idx)
	z <- abs(estimates[nd_idx] / ses[nd_idx])
	pw <- .compute_p_values(estimates[nd_idx], ses[nd_idx])
	maxpts <- .mvtnorm_maxpts(m)

	n_missed <- 0L
	n_tol_missed <- 0L
	max_error <- NA_real_
	worst_abseps <- NA_real_
	n_other_missed <- 0L
	other_msg <- NA_character_
	any_retried <- FALSE

	for (j in seq_len(m)) {
		set.seed(1L)
		abseps_j <- .mvtnorm_pval_abseps(pw[j], m)
		res <- .mvtnorm_pmvnorm_with_retry(
			lower = rep(-z[j], m),
			upper = rep(z[j], m),
			corr = rho,
			maxpts = maxpts,
			abseps = abseps_j
		)
		if (!isTRUE(res$ok)) {
			n_missed <- n_missed + 1L
			if (isTRUE(res$retried)) {
				any_retried <- TRUE
			}
			if (
				identical(res$msg, "Completion with error > abseps") &&
					is.numeric(res$error) &&
					length(res$error) == 1L &&
					is.finite(res$error)
			) {
				n_tol_missed <- n_tol_missed + 1L
				if (is.na(max_error) || res$error > max_error) {
					max_error <- res$error
					worst_abseps <- res$abseps
				}
			} else {
				n_other_missed <- n_other_missed + 1L
				if (
					is.na(other_msg) &&
						is.character(res$msg) &&
						length(res$msg) == 1L &&
						!is.na(res$msg) &&
						nzchar(res$msg)
				) {
					other_msg <- res$msg
				}
			}
		}
		adj[nd_idx[j]] <- min(
			min(1, m * pw[j]),
			max(pw[j], 1 - as.numeric(res$prob))
		)
	}

	list(
		adjusted_p_values = adj,
		n_missed = n_missed,
		n_tol_missed = n_tol_missed,
		max_error = max_error,
		worst_abseps = worst_abseps,
		n_other_missed = n_other_missed,
		other_msg = other_msg,
		any_retried = any_retried
	)
}

#' @title Which effects of a band's family are non-degenerate
#' @description Non-degenerate when `v_unit > .Machine$double.eps *
#'   max(v_unit, v_ref)` (`v_unit = v / w2`, `0` where `w2 == 0`; Remark
#'   `nondegeneracy.remark`). `v_ref` keeps classification invariant to
#'   response units and dividing by `w2` keeps it invariant to contrast scaling.
#' @param v Numeric vector of effect variances (or common positive multiple).
#' @param v_ref Numeric scalar reference variance on the same scale as `v`.
#' @param w2 Numeric vector/scalar of squared contrast-row norms (`0` -> degenerate).
#' @return Logical vector (`TRUE` = non-degenerate).
#' @keywords internal
#' @noRd
.band_nondegenerate <- function(v, v_ref, w2) {
	v_unit <- v / w2
	v_unit[w2 == 0] <- 0
	v_unit > .Machine$double.eps * max(v_unit, v_ref)
}

#' @title Conservative (Cauchy-Schwarz) combined standard error
#' @description `sqrt(v1 + v2 + 2 * sqrt(v1 * v2))` (equivalently
#'   `sqrt(v1) + sqrt(v2)`), matching the conservative overall-ATT SE.
#' @param v1,v2 Non-negative numeric vectors of length `K`
#'   (`diag(Sigma_1) + diag(Sigma_3)`, `diag(Sigma_2)`).
#' @return Numeric vector of length `K`.
#' @keywords internal
#' @noRd
.cauchy_schwarz_se <- function(v1, v2) {
	sqrt(v1 + v2 + 2 * sqrt(v1 * v2))
}

#' @title Assemble a `simultaneous_cis` result object
#' @description Shared schema builder for the analytic, degenerate, and
#'   bootstrap returns (bootstrap appends `extras` and high-dim diagnostics).
#' @param ci Per-effect CI data frame.
#' @param adjusted_p_values Numeric vector of length `K`.
#' @param critical_value,pointwise_critical_value,bonferroni_critical_value
#'   Numeric scalar critical values.
#' @param family,alpha,K Family name, significance level, and effect count.
#' @param extras Named list of additional fields (default empty).
#' @return A `"simultaneous_cis"` list.
#' @keywords internal
#' @noRd
.assemble_simultaneous_cis_result <- function(
	ci,
	adjusted_p_values,
	critical_value,
	pointwise_critical_value,
	bonferroni_critical_value,
	family,
	alpha,
	K,
	extras = list()
) {
	out <- c(
		list(
			ci = ci,
			adjusted_p_values = adjusted_p_values,
			critical_value = critical_value,
			pointwise_critical_value = pointwise_critical_value,
			bonferroni_critical_value = bonferroni_critical_value,
			family = family,
			alpha = alpha,
			K = K
		),
		extras
	)
	class(out) <- "simultaneous_cis"
	out
}

#' @title Fit a simultaneous band for one CI family (fault-tolerant)
#' @description Shared wrapper for `.apply_simultaneous_catt_band()` and
#'   `.event_study_simultaneous_bounds()`: runs `.simultaneous_cis_impl()`
#'   under `suppressMessages()` with `warn_degenerate_highdim = FALSE`,
#'   degrades to `NULL` on ordinary errors or row-count mismatch, and defers
#'   specific classed conditions past `tryCatch()`.
#' @details **Deferred conditions (owns the deferral inventory).**
#'   `fetwfe_highdim_postselection_band`, `fetwfe_negative_variance_floored`,
#'   and `fetwfe_mvtnorm_tolerance` are captured and muffled inside `tryCatch()`
#'   and re-raised outside it so `options(warn = 2)` cannot convert them into
#'   swallowed errors that silently degrade simultaneous bands to pointwise.
#'   `fetwfe_negative_variance_catastrophic` is captured by a class-specific
#'   `tryCatch()` handler (a `stop()` inside it would be caught by the sibling
#'   `error` handler) and re-raised via `stop(fatal)` **before** pending
#'   warnings and before either `NULL` return, so a broken PSD invariant
#'   supersedes warnings while a warn-then-degrade call still warns and
#'   degrades. `.event_study_quiet()` muffles only
#'   `fetwfe_highdim_postselection_band`.
#' @param x A fitted estimator object.
#' @param family `"cohort"` or `"event_study"`.
#' @param alpha Numeric significance level.
#' @param expected_rows Expected row count of `sci$ci` (mismatch -> `NULL`).
#' @param warn_highdim_postselection Logical; **must default to `FALSE`** (tests
#'   call this helper positionally with 4 args inside `expect_no_warning()`).
#' @param warn_caller Public caller prefix forwarded to the worker.
#' @return `list(ci_low, ci_high, adjusted_p_values)` or `NULL`.
#' @keywords internal
#' @noRd
.fit_band_for_family <- function(
	x,
	family,
	alpha,
	expected_rows,
	warn_highdim_postselection = FALSE,
	warn_caller = "simultaneousCIs()"
) {
	# Capture deferred warnings/errors inside `tryCatch()` and re-raise below
	# (see `@details`). Lists for floor/mvtnorm so multiple firings aren't lost.
	pending <- NULL
	pending_floor <- list()
	pending_mvtnorm <- list()
	fatal <- NULL
	sci <- tryCatch(
		withCallingHandlers(
			suppressMessages(
				.simultaneous_cis_impl(
					x = x,
					family = family,
					alpha = alpha,
					contrasts = NULL,
					has_valid_ses = TRUE,
					warn_degenerate_highdim = FALSE,
					warn_highdim_postselection = warn_highdim_postselection,
					warn_caller = warn_caller
				)
			),
			fetwfe_highdim_postselection_band = function(w) {
				pending <<- w
				invokeRestart("muffleWarning")
			},
			fetwfe_negative_variance_floored = function(w) {
				pending_floor[[length(pending_floor) + 1L]] <<- w
				invokeRestart("muffleWarning")
			},
			fetwfe_mvtnorm_tolerance = function(w) {
				pending_mvtnorm[[length(pending_mvtnorm) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		),
		# Must capture (not `stop(e)`): sibling `error = function(e) NULL` would
		# catch an error raised inside this handler.
		fetwfe_negative_variance_catastrophic = function(e) {
			fatal <<- e
			NULL
		},
		error = function(e) NULL
	)
	# Re-raise order is load-bearing: `stop(fatal)` first, then pending warnings
	# before either `NULL` return (see `@details`).
	if (!is.null(fatal)) {
		stop(fatal)
	}
	if (!is.null(pending)) {
		warning(pending)
	}
	for (w in pending_floor) {
		warning(w)
	}
	for (w in pending_mvtnorm) {
		warning(w)
	}
	if (is.null(sci)) {
		return(NULL)
	}
	if (nrow(sci$ci) != expected_rows) {
		return(NULL)
	}
	list(
		ci_low = sci$ci$simultaneous_ci_low,
		ci_high = sci$ci$simultaneous_ci_high,
		adjusted_p_values = sci$adjusted_p_values
	)
}

#' @title Recompute cohort-family CIs as simultaneous bands (fit-time)
#' @description Returns simultaneous bounds and adjusted p-values aligned to
#'   `x$catt_df` cohort order, or `NULL` when SEs are unavailable or band
#'   construction degrades.
#' @param x A fitted `fetwfe`/`fetwfe_etwfe`/`betwfe`/`twfeCovs` object.
#' @param alpha Numeric significance level.
#' @param has_valid_ses Logical; whether valid SEs are available.
#' @return `list(ci_low, ci_high, adjusted_p_values)` (length `G`) or `NULL`.
#' @keywords internal
#' @noRd
.apply_simultaneous_catt_band <- function(x, alpha, has_valid_ses) {
	if (!isTRUE(has_valid_ses)) {
		return(NULL)
	}
	# Positional alignment relies on `.build_psi_tes_for_family("cohort")`
	# matching `catt_df` order. Deferred diagnostic conditions still propagate
	# per `.fit_band_for_family()` `@details`.
	.fit_band_for_family(
		x,
		"cohort",
		alpha,
		nrow(x$catt_df),
		warn_highdim_postselection = FALSE
	)
}

#' @title Apply the fit's `ci_type` to its cohort-family bounds (fit-time)
#' @description When `out$ci_type == "simultaneous"`, applies
#'   `.apply_simultaneous_catt_band()`, overwrites `catt_df` bounds/`p_value`
#'   and sets `catt_band_applied = TRUE` (read by `.band_label()` in
#'   `R/class_helpers.R`) if non-`NULL`, and re-validates via
#'   `.assert_estimator_object()`.
#' @param out A fitted `fetwfe`/`fetwfe_etwfe`/`betwfe`/`twfeCovs` object.
#' @param alpha Numeric significance level.
#' @return Updated `out` (or unchanged when pointwise or degraded).
#' @keywords internal
#' @noRd
.finalize_ci_type <- function(out, alpha) {
	if (!identical(out$ci_type, "simultaneous")) {
		return(out)
	}
	band <- .apply_simultaneous_catt_band(
		out,
		alpha = alpha,
		has_valid_ses = out$internal$calc_ses
	)
	if (!is.null(band)) {
		# `catt_df` S3 `$<-` only intercepts legacy Title-Case names; these fall
		# through to `$<-.data.frame`.
		cd <- out$catt_df
		cd$ci_low <- band$ci_low
		cd$ci_high <- band$ci_high
		cd$p_value <- band$adjusted_p_values
		out$catt_df <- cd
		# Initialized to FALSE in `.assemble_ols_estimator()` /
		# `.assemble_bridge_estimator()`; only set TRUE on actual overwrite.
		out$catt_band_applied <- TRUE
	}
	.assert_estimator_object(out)
	out
}

#' @title Build the `K x num_treats` `psi_tes` contrast matrix for a family
#' @param family,contrasts,G,T,num_treats,cohort_offsets_int,first_inds,cohort_probs_overall
#'   See `.simultaneous_cis_impl()`.
#' @return A numeric `K x num_treats` matrix.
#' @keywords internal
#' @noRd
.build_psi_tes_for_family <- function(
	family,
	contrasts,
	G,
	T,
	num_treats,
	cohort_offsets_int,
	first_inds,
	cohort_probs_overall
) {
	if (family == "custom") {
		if (is.null(contrasts)) {
			stop(
				"simultaneousCIs(): family = 'custom' requires a `contrasts` ",
				"matrix (K x num_treats).",
				call. = FALSE
			)
		}
		if (
			!is.matrix(contrasts) ||
				!is.numeric(contrasts) ||
				nrow(contrasts) < 1L ||
				ncol(contrasts) != num_treats ||
				any(!is.finite(contrasts))
		) {
			stop(
				"simultaneousCIs(): `contrasts` must be a numeric matrix with ",
				"at least one row, exactly num_treats = ",
				num_treats,
				" columns, and all finite entries.",
				call. = FALSE
			)
		}
		return(unname(contrasts))
	}

	if (family == "cohort") {
		# ORDER-INVARIANT: g = 1:G matches `getCohortATTsFinal()`'s `catt_df`
		# row order for positional binding in `.apply_simultaneous_catt_band()`.
		psi_tes <- matrix(0, nrow = G, ncol = num_treats)
		for (g in 1:G) {
			block <- .cohort_block_inds(g, G, first_inds, num_treats)
			psi_tes[g, block] <- 1 / length(block)
		}
		return(psi_tes)
	}

	if (family == "all_post_treatment") {
		return(diag(num_treats))
	}

	event_times <- .reached_event_times(cohort_offsets_int, T)
	K <- length(event_times)
	psi_tes <- matrix(0, nrow = K, ncol = num_treats)
	for (kk in seq_len(K)) {
		e <- event_times[kk]
		V_e <- which(cohort_offsets_int <= T - e)
		if (length(V_e) == 0L) {
			next
		}
		probs_Ve <- cohort_probs_overall[V_e]
		S_V <- sum(probs_Ve)
		if (!is.finite(S_V) || S_V <= 0) {
			next
		}
		weights_Ve <- probs_Ve / S_V
		for (j in seq_along(V_e)) {
			psi_tes[kk, first_inds[V_e[j]] + e] <- weights_Ve[j]
		}
	}
	psi_tes
}

#' @title Build the per-effect Jacobian list for a family's `Sigma_2` block
#' @description Non-zero only for `family = "event_study"`. Zero for `"cohort"`,
#'   `"all_post_treatment"`, and `"custom"` (for `"custom"`, assumes contrasts
#'   operate on fixed per-cell effects; anti-conservative if a custom contrast
#'   pools cohorts with estimated probability weights).
#' @param family,K,G,T,cohort_offsets_int,first_inds,cohort_probs_overall,d_inv_treat_sel
#'   See `.simultaneous_cis_impl()`.
#' @return Length-`K` list of `G x ncol(d_inv_treat_sel)` matrices.
#' @keywords internal
#' @noRd
.build_j_list_for_family <- function(
	family,
	K,
	G,
	T,
	cohort_offsets_int,
	first_inds,
	cohort_probs_overall,
	d_inv_treat_sel
) {
	p_sel <- ncol(d_inv_treat_sel)
	zero_jac <- matrix(0, nrow = G, ncol = p_sel)

	if (family == "event_study") {
		event_times <- .reached_event_times(cohort_offsets_int, T)
		return(lapply(seq_len(K), function(kk) {
			e <- event_times[kk]
			V_e <- which(cohort_offsets_int <= T - e)
			.build_jacobian(
				cohort_probs_overall = cohort_probs_overall,
				G = G,
				d_inv_treat_sel = d_inv_treat_sel,
				mode = "per_effect_masked",
				V_e = V_e,
				first_inds = first_inds,
				e = e
			)
		}))
	}

	rep(list(zero_jac), K)
}

#' @title Build the `effect` column labels for a family
#' @param family,K,G,T,cohort_offsets_int See `.simultaneous_cis_impl()`.
#' @param cohort_labels From `.resolve_cohort_offsets_and_first_inds()`; `NULL`
#'   falls back to `cohort_offsets_int`.
#' @return Character vector of length `K`.
#' @keywords internal
#' @noRd
.effect_labels_for_family <- function(
	family,
	K,
	G,
	T,
	cohort_offsets_int,
	cohort_labels
) {
	if (family == "event_study") {
		return(paste0("e", .reached_event_times(cohort_offsets_int, T)))
	}
	if (family == "cohort") {
		cohorts <- if (is.null(cohort_labels)) {
			cohort_offsets_int[seq_len(G)]
		} else {
			cohort_labels[seq_len(G)]
		}
		return(paste0("Cohort ", cohorts))
	}
	if (family == "all_post_treatment") {
		return(paste0("cell_", seq_len(K)))
	}
	paste0("contrast_", seq_len(K))
}

#' @title Print a simultaneous-confidence-interval object
#' @description Compact display of a [simultaneousCIs()] result: the family, `K`,
#'   and `alpha`; the simultaneous / pointwise / Bonferroni critical values; the
#'   high-dimensional desparsified-band diagnostics (only in the `p >= NT`
#'   regime); and the per-effect interval table.
#' @param x A `"simultaneous_cis"` object from [simultaneousCIs()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.simultaneous_cis <- function(x, ...) {
	cat("Parametric simultaneous (1 - alpha) confidence intervals\n")
	cat(sprintf("Family: %s, K = %d, alpha = %g\n", x$family, x$K, x$alpha))
	cat(sprintf(
		"Simultaneous critical value: %.4f (pointwise %.4f, Bonferroni %.4f)\n",
		x$critical_value,
		x$pointwise_critical_value,
		x$bonferroni_critical_value
	))
	if (identical(x$regime, "high-dimensional")) {
		.print_highdim_diagnostics(x)
	}
	cat("\n")
	print(x$ci, row.names = FALSE, right = TRUE)
	invisible(x)
}

#' @title Print the high-dimensional desparsified-band diagnostics
#' @description Shared by `print.simultaneous_cis` and `print.debiased_att` in
#'   the `p >= NT` regime (Theorems `debiased.highdim.joint.thm` and
#'   `debiased.highdim.thm`).
#' @param x A high-dim `"simultaneous_cis"` or `"debiased_att"` object.
#' @return `invisible(NULL)`.
#' @keywords internal
#' @noRd
.print_highdim_diagnostics <- function(x) {
	is_band <- inherits(x, "simultaneous_cis")
	if (is_band) {
		cat(
			"High-dimensional (p >= NT) desparsified band\n",
			"  [family-wise coverage near nominal in event-study simulations whose\n",
			"  effects do not vary with the covariates; diagnostics below]\n",
			sep = ""
		)
	} else {
		cat(
			"High-dimensional (p >= NT) desparsified interval\n",
			"  [overall-ATT coverage near nominal in simulations whose effects do\n",
			"  not vary with the covariates; diagnostics below]\n",
			sep = ""
		)
	}
	sel <- if (identical(x$lambda_c_selection, "cv")) "CV-selected" else "fixed"
	cat(sprintf(
		"  nodewise penalty: lambda_c = %.4g (%s); lambda_node in [%.4g, %.4g]\n",
		x$lambda_c,
		sel,
		min(x$lambda_node),
		max(x$lambda_node)
	))
	nk <- length(x$converged)
	# Use `.riesz_feasible()` (matching the warning gate; strict `<=` fails
	# when the solver binds near the tolerance).
	nfeas <- sum(.riesz_feasible(x$feasibility, x$lambda_node))
	feas_ratio <- x$feasibility / x$lambda_node
	feas_ratio <- feas_ratio[is.finite(feas_ratio)]
	worst_txt <- if (length(feas_ratio)) {
		sprintf(" (worst feasibility/lambda_node = %.4g)", max(feas_ratio))
	} else {
		""
	}
	cat(sprintf(
		"  nodewise directions: %d/%d converged, %d/%d KKT-feasible%s\n",
		sum(x$converged),
		nk,
		nfeas,
		nk,
		worst_txt
	))
	if (!is.null(x$propensity_feasibility)) {
		pk <- length(x$propensity_converged)
		cat(sprintf(
			"  propensity channel (#309): %d/%d converged, %d/%d KKT-feasible\n",
			sum(x$propensity_converged),
			pk,
			sum(.riesz_feasible(
				x$propensity_feasibility,
				x$propensity_lambda_node
			)),
			pk
		))
	}
	invisible(NULL)
}

#' @title Tidy a simultaneous-confidence-interval object
#' @description One row per effect for a [simultaneousCIs()] result, in `broom`
#'   form: the simultaneous band as `conf.low` / `conf.high`, plus the pointwise
#'   band as `pointwise.conf.low` / `pointwise.conf.high`.
#' @param x A `"simultaneous_cis"` object from [simultaneousCIs()].
#' @param ... Ignored.
#' @return A data frame with one row per effect and columns `term`, `estimate`,
#'   `conf.low`, `conf.high`, `pointwise.conf.low`, and `pointwise.conf.high`.
#' @importFrom generics tidy
#' @export
tidy.simultaneous_cis <- function(x, ...) {
	data.frame(
		term = x$ci$effect,
		estimate = x$ci$estimate,
		conf.low = x$ci$simultaneous_ci_low,
		conf.high = x$ci$simultaneous_ci_high,
		pointwise.conf.low = x$ci$pointwise_ci_low,
		pointwise.conf.high = x$ci$pointwise_ci_high,
		stringsAsFactors = FALSE
	)
}

#' @title Plot a simultaneous-confidence-interval object
#' @description Draws the per-effect estimates with both bands overlaid -- the
#'   wider simultaneous band (error bars) on top of the narrower pointwise band
#'   (thick line range) -- for a [simultaneousCIs()] result, so the family-wise
#'   vs per-effect coverage trade-off is visible.
#' @param x A `"simultaneous_cis"` object from [simultaneousCIs()].
#' @param ... Ignored.
#' @return A `ggplot` object.
#' @note Requires the `ggplot2` package (in Suggests). Install via
#'   `install.packages("ggplot2")` if it is not already installed. Matches
#'   `R/plot.R`'s `.plot_estimator` precedent for ggplot2-dependent plot
#'   methods.
#' @export
plot.simultaneous_cis <- function(x, ...) {
	if (!requireNamespace("ggplot2", quietly = TRUE)) {
		stop(
			"plot.simultaneous_cis requires ggplot2. Install via ",
			"install.packages('ggplot2').",
			call. = FALSE
		)
	}
	df <- x$ci
	df$effect_idx <- seq_len(nrow(df))
	ggplot2::ggplot(
		df,
		ggplot2::aes(x = effect_idx, y = estimate)
	) +
		ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
		ggplot2::geom_errorbar(
			ggplot2::aes(
				ymin = simultaneous_ci_low,
				ymax = simultaneous_ci_high
			),
			width = 0.2
		) +
		ggplot2::geom_linerange(
			ggplot2::aes(
				ymin = pointwise_ci_low,
				ymax = pointwise_ci_high
			),
			linewidth = 1
		) +
		ggplot2::geom_point(size = 2) +
		ggplot2::scale_x_continuous(
			breaks = df$effect_idx,
			labels = df$effect
		) +
		ggplot2::labs(
			x = "Effect",
			y = "Estimate",
			title = sprintf(
				"Simultaneous (thin) vs pointwise (thick) %g%% CIs",
				100 * (1 - x$alpha)
			)
		)
}
