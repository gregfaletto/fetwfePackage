# Parametric simultaneous confidence intervals over families of treatment
# effects for fetwfe / etwfe / betwfe / twfeCovs (#192).
#
# The simultaneous (family-wise) critical value c_{1 - alpha} is the
# (1 - alpha) quantile of max_k |Z_k| under Z ~ N(0, cov2cor(Sigma)), computed
# deterministically via mvtnorm::qmvnorm(). The joint covariance Sigma is
# reconstructed at call time from the fit's stored slots (mirroring how
# eventStudy() reconstructs per-event-time variances) using the K-effect
# generalizations of the package's variance machinery
# (.assemble_joint_cov_var1 / .assemble_joint_cov_var2 in
# R/variance_machinery.R).

# Bare column names referenced inside ggplot2::aes() in
# plot.simultaneous_cis() are intentional (NSE); declare them here so R CMD
# check doesn't emit a "no visible binding for global variable" NOTE (matches
# the pattern in R/plot.R and R/event_study.R).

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
#'   defined). For `family = "event_study"` the bootstrap additionally perturbs
#'   the per-unit cohort-probability (propensity) influence function with its own
#'   independent multiplier stream -- a two-channel bootstrap matching the
#'   analytic variance `Sigma = Sigma_1 + Sigma_2` (the event-study family is the
#'   one whose `Sigma_2` is non-zero, because each event-time effect pools across
#'   cohorts weighted by the estimated cohort probabilities). When the (full)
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
#'   separately simulated. As with the scalar, validity rests on the sparsity /
#'   restricted-eigenvalue primitives (assumed, not proved), so inspect the
#'   returned `feasibility` / `converged` diagnostics. The
#'   desparsified path covers all
#'   four families (a high-dimensional `family = "event_study"` fit additionally
#'   carries the propensity channel `F_pi`). In the high-dimensional regime the
#'   band is centered on the **debiased** estimate (the high-dimensional FETWFE
#'   theory correction), not
#'   the post-selection bridge estimate; fixed-p bands center on the (unbiased)
#'   bridge estimate as before. Because this desparsified bootstrap band is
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
#' **Joint covariance.** The `K x K` covariance `Sigma = Sigma_1 + Sigma_2` is
#' reconstructed at call time from the fit's stored slots (design matrix,
#' selected support, `theta_hat` / `beta_hat`, `cohort_probs_overall`,
#' `sig_eps_sq`). `Sigma_1` is the regression-coefficient piece and `Sigma_2`
#' the cohort-probability piece, generalizing the package's per-point variance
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
#' bootstrap band, whose family-wise coverage is validated near-nominally in
#' simulation (shown in a revision of Faletto (2025) in preparation; see
#' `vignette("inference_vignette")`).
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
#' inside `print()`, `summary()`, or `plot()`, all three of which muffle it; of
#' those, `print()` and `summary()` render a two-line caveat under their CATT
#' preview instead, and `plot()` renders none. It also does not fire on the
#' `p >= NT` all-zero-support path, which returns a degenerate band and carries
#' its own (#304) condition already.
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
#' device), and the package's default cohort sample-proportions estimator
#' satisfies the outcome-free influence-function condition under which
#' regression and propensity-score noise are asymptotically orthogonal (shown
#' in a revision of Faletto (2025) in preparation; see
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

#-------------------------------------------------------------------------------
# The exact error simultaneousCIs() raises when the recomputed Gram on the
# selected support is singular, on the ANALYTIC path only. Single-sourced
# (#429): the live call site below, tests/testthat/test-recompute-gram-sandwich-400.R
# and tests/testthat/test-singular-gram-call-site-policy-429.R all read this, so
# the copies cannot drift. Previously the live text and the test's were two
# hand-kept literals and no test read the live one -- rewriting it left the
# whole suite green.
#
# What pins the TEXT is narrower than what pins the routing. Every
# expect_identical() against this constant is a tautology with respect to its
# content, since both sides read the same symbol; those assertions pin that the
# call site still routes THIS message through the helper unmodified (mutating
# either reddens them). The only thing holding the wording itself is the pair of
# grepl(..., fixed = TRUE) anchors in test-singular-gram-call-site-policy-429.R,
# which run against the message a live simultaneousCIs() call actually raised.
#
# NOT for the bootstrap path: .simultaneous_cis_bootstrap()'s singular-Gram
# error lives in R/simultaneous_bootstrap.R and says something different. This
# message's remedy sentence is "use method = 'bootstrap'", which would be
# nonsense there.
#-------------------------------------------------------------------------------

.SINGULAR_GRAM_ANALYTIC_STOP_MSG <- paste0(
	"simultaneousCIs(): the Gram matrix on the selected support is not ",
	"invertible; the analytic method's assumptions are not satisfied. ",
	"For a high-dimensional (p >= NT) design, use method = 'bootstrap'."
)

#' @title Text of the high-dimensional post-selection-fallback warning
#' @description Builds the message signaled (as the classed condition
#'   `"fetwfe_highdim_postselection_band"`) whenever a `p >= NT` call returns
#'   the fixed-`p` post-selection band rather than a uniformly-valid one (#433).
#'   One text, two leads: on a non-`fetwfe` fit the estimator itself has no
#'   desparsified band on either route; on a `fetwfe` fit the *analytic route*
#'   builds none, even though `method = "bootstrap"` would. The remedy sentence
#'   comes from `.highdim_band_remedy()` (`R/utility.R`); see that helper for
#'   its callers.
#' @details Three substrings are load-bearing and must survive any rewording.
#'   `no desparsified band` is the discriminating anchor the #433 tests match on
#'   (`fixed = TRUE`) and it must appear on **both** branches -- including the
#'   `fetwfe` one, where it describes the analytic route rather than the
#'   estimator, because `tests/testthat/test-simultaneous-bootstrap-highdim-142.R`
#'   asserts it on an analytic call against a `fetwfe` fit. `unreliable` is what
#'   `tests/testthat/test-betwfe-highdim-band-coverage-308.R` and
#'   `test-simultaneous-bootstrap-highdim-142.R` currently match the #308
#'   warning through (their `under-?cover` alternative never matches, because
#'   the text writes `UNDER-COVERS` and `grepl()` is case-sensitive; that is
#'   issue #458's to repair, not this text's). And `method = "bootstrap"` is the
#'   `fetwfe` remedy the tests read.
#'
#'   **The `<caller>():` prefix is a parameter, not a literal.** Every message
#'   in this file carries the name of the door whose contract it is about, and
#'   this is the first one reachable through *two* public doors: the
#'   `simultaneousCIs()` accessor and `eventStudy()` (via
#'   `.fit_band_for_family()`, whose fit-time caller opts out and whose
#'   event-study caller opts in). Hardcoding `simultaneousCIs()` was wrong on
#'   the `eventStudy()` route -- worst on the non-`fetwfe` branch, where the
#'   remedy is `use a fetwfe() fit` and so names no accessor at all, leaving the
#'   prefix pointing at a function the user neither called nor is being sent to.
#'   A new caller must pass its own name.
#' @param is_fetwfe Logical scalar; `inherits(x, "fetwfe")`.
#' @param caller Character scalar; the public function the user called, written
#'   as it would be typed (`"simultaneousCIs()"`, `"eventStudy()"`). Used only
#'   as the message prefix.
#' @return A length-1 character; the full warning message.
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
#' @description Reconstructs the K x K joint covariance from the fit's stored
#'   slots, computes the simultaneous critical value via `mvtnorm::qmvnorm()`,
#'   and assembles the `simultaneous_cis` result. Class-aware shims read the
#'   FETWFE-vs-OLS-family slot shapes. See the file-level comment.
#' @param x A validated fitted estimator object.
#' @param family Character (already `match.arg`-resolved by the caller).
#' @param alpha Numeric significance level, or `NULL` to inherit `.alpha_of(x)`
#'   (the level the fit's bands were built at).
#' @param contrasts For `family = "custom"`, the `K x num_treats` contrast
#'   matrix; `NULL` otherwise.
#' @param has_valid_ses Logical; from `.check_for_simultaneous_cis()`.
#' @return An object of S3 class `"simultaneous_cis"`.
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
	# Severity of the high-dim (p >= NT) all-zero degenerate early-exit: a direct
	# user accessor call warns (default); the silent fit-time band precompute
	# (`.apply_simultaneous_catt_band()`, wrapped in suppressMessages()) passes
	# FALSE so it stays a message() and fitting does not chatter. See #304.
	warn_degenerate_highdim = TRUE,
	# Severity of the high-dim (p >= NT) post-selection-fallback warning (#433),
	# the same convention one line up. A direct accessor call warns (default);
	# `.fit_band_for_family()` forwards its own parameter, which the fit-time
	# precompute leaves FALSE and the eventStudy() path sets TRUE. Note this
	# default is TRUE while `.fit_band_for_family()`'s is FALSE: the loud
	# default belongs on the worker so a future caller inherits the warning
	# rather than inheriting silence.
	warn_highdim_postselection = TRUE,
	# Name of the PUBLIC door the user called, used only as the #433 message
	# prefix (every message in this file names its own door). The default is
	# right for the accessor's own dispatch body; the eventStudy() route overrides it
	# through `.fit_band_for_family()`. See
	# `.highdim_postselection_band_message()`'s @details.
	warn_caller = "simultaneousCIs()"
) {
	# --- 1. Argument validation (mvtnorm guard deferred to step 11). ---
	# `alpha = NULL` (the accessor default) inherits the level the fit's catt_df /
	# displayed simultaneous bands were built at (`.alpha_of(x)`), matching
	# `eventStudy()` and every other accessor (#324); an explicit `alpha`
	# overrides. Internal callers (the fit-time band precompute, the event-study
	# bounds helper) always pass an explicit `alpha`, so they are unaffected.
	if (is.null(alpha)) {
		alpha <- .alpha_of(x)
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
	}

	# --- 2. Read fit slots via class-aware shims. ---
	is_fetwfe <- inherits(x, "fetwfe")
	X_final <- if (is_fetwfe) x$internal$X_final else x$X_final
	y_final <- if (is_fetwfe) x$internal$y_final else x$y_final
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

	# --- 3. Resolve cohort-time offsets + first_inds (same helper eventStudy
	#        uses; preserves scattered-cohort support). ---
	offs <- .resolve_cohort_offsets_and_first_inds(x, G = G, T = T_)
	cohort_offsets_int <- offs$cohort_offsets_int
	first_inds <- offs$first_inds

	# twfeCovs estimates a single pooled treatment effect PER COHORT (so
	# `treat_inds` has length G = num_treats, and each effect is already a
	# cohort ATT), not one effect per (g, t) cell. There is therefore no
	# event-time or per-cell structure to expand: only the `cohort` and
	# `custom` families are well-defined (this is why eventStudy() excludes
	# twfeCovs). Override first_inds to the per-cohort
	# singletons and reject the per-cell families with a clear message.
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

	# --- 4. Build the K x num_treats psi_tes matrix (row k = the contrast
	#        that picks effect k out of the (g, t) treatment-effect vector). ---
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

	# --- 5. Edge case 1: no valid SEs -> stop(), EXCEPT the Omega-free band. ---
	# `calc_ses = FALSE` fits carry no analytic SEs. The one
	# exception is the desparsified high-dimensional band: a `p >= NT` fetwfe fit
	# under `method = "bootstrap"` builds a cluster-robust simultaneous band from the
	# empirical per-unit influence function -- no GLS whitening, no `sig_eps_sq` --
	# exactly as debiasedATT() does for the overall ATT (#307, #313). Every other
	# calc_ses = FALSE case still errors. `p`, `N`, `T_`,
	# `is_fetwfe`, and the resolved `method` are all already in scope here.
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

	# --- 6. Determine the selected support (theta-space for FETWFE, beta-space
	#        for the OLS family + BETWFE); single-sourced via
	#        .resolve_selected_support(). ---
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

	# --- 7. Degenerate support: the bridge zeroed every treatment effect. Normally
	#        return a degenerate all-zero band. EXCEPT the high-dim (p >= NT) fetwfe
	#        BOOTSTRAP case (#304): there the desparsified band center
	#        (`estimates + colSums(F_reg)/(N*T)`) is generally NON-zero and
	#        informative -- the bootstrap re-fits its OWN q=1 nuisance and builds
	#        `targets` from the full design, both selection-independent -- so fall
	#        THROUGH to the desparsified dispatch below rather than the all-zero band.
	#        Every other case still returns the degenerate band: fixed-p (an all-zero
	#        bridge genuinely means an empty support / zero estimate, consistent with
	#        selection consistency), `method = "analytic"` (no Gram inverse in
	#        high-dim anyway), and non-fetwfe high-dim (betwfe -- no desparsified
	#        path). A direct accessor call to one of those WARNS (the debiased center
	#        is bypassed); the silent fit-time precompute passes
	#        `warn_degenerate_highdim = FALSE` and keeps the message(). ---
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
		return(.assemble_simultaneous_cis_result(
			ci = ci,
			adjusted_p_values = rep(NA_real_, K),
			critical_value = pointwise_crit,
			pointwise_critical_value = pointwise_crit,
			bonferroni_critical_value = bonferroni_crit,
			family = family,
			alpha = alpha,
			K = K
		))
	}

	# --- 7b. High-dimensional (p >= NT) post-selection fallback (#433). Every
	#         `p >= NT` call that reaches this point builds the fixed-p
	#         post-selection band on the selected support -- a band the #308
	#         coverage study measures at roughly 0.09 against 0.95 nominal --
	#         EXCEPT the one route that builds the uniformly-valid desparsified
	#         band: a fetwfe fit under `method = "bootstrap"`. So warn on the
	#         complement of that route. This covers a non-fetwfe fit on EITHER
	#         method (the fold-in of the old bootstrap-only #308 warning) and a
	#         fetwfe fit on the analytic default.
	#
	#         Placement is load-bearing in both directions. It sits AFTER the
	#         degenerate early return above, so an all-zero-support fit keeps
	#         only its own #304 condition (warning twice about one band is
	#         noise, and the #304 text already says "treat this as unreliable");
	#         and BEFORE the analytic Sigma assembly, so the user learns the
	#         band is post-selection even on the calls that go on to fail at
	#         the singular-Gram `stop()` in step 9 (`on_singular = "stop"` with
	#         `.SINGULAR_GRAM_ANALYTIC_STOP_MSG`, whose own text is written for
	#         this same `p >= NT` set).
	#
	#         It is NOT a promise that a call which warns is a call that
	#         returns a band. A warn-then-stop is reachable and measured:
	#         force a singular selected-support Gram on a `p >= NT` fit and
	#         this site warns, then step 9 stops. Three further `stop()`s
	#         follow (the cov2cor failure, the invalid-correlation guard, and
	#         the mvtnorm guard). A singular Gram in this regime is the
	#         package's signature failure mode, not an exotic case.
	#
	#         Signaled as a CLASSED condition, not a plain string: the three
	#         internal `eventStudy()` callers (print / summary / plot) muffle it
	#         by class via `.event_study_quiet()`, and users can catch it the
	#         same way. A bare `warning(msg)` here would pass every text-matching
	#         test while silently disarming that muffling. ---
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

	# --- 8. Shape Psi (p_sel x K): map each effect's per-cell contrast into the
	#        selected support (theta-space for FETWFE, beta-space for OLS family).
	#        Used by both the analytic Sigma assembly and the bootstrap IF. The
	#        empty selected-support case (`d_inv_treat_sel = NULL`) is reachable ONLY
	#        via the #304 high-dim-bootstrap fall-through above (every other empty
	#        support returned at the degenerate early-exit); there the high-dim
	#        branch uses `targets` (full design), never this `Psi`, so a `K x 0`
	#        placeholder suffices and must just not error on `m %*% NULL`. ---
	Psi <- if (length(sel_treat_inds_shifted) == 0L) {
		matrix(0, nrow = K, ncol = 0L)
	} else {
		t(psi_tes_mat %*% d_inv_treat_sel)
	}

	# --- Bootstrap method (#142): build + perturb the per-unit IF matrix instead
	#     of the analytic qmvnorm critical value. Runs BEFORE getGramInv() so the
	#     high-dimensional p >= NT regime (singular Gram, no analytic inverse, so
	#     the nodewise/desparsified direction is used) is reachable; returns early
	#     with the same S3 shape (+ method/B/seed/diagnostics fields). ---
	if (identical(method, "bootstrap")) {
		# High-dimensional full `p >= NT`: build the per-effect full theta-space
		# directions `targets = A' a_beta` (A the inverse fusion transform), the
		# input to the full-design desparsified construction. The desparsified path
		# is FETWFE-only (the only estimator with a regularized `p >= NT` fit); a
		# non-fetwfe `p >= NT` fit (e.g. betwfe) leaves `targets` NULL and falls
		# through to the fixed-p selected-support construction. That case has
		# already warned ABOVE, at the shared step-7b `p >= NT` post-selection
		# site (#433); the branch that used to carry the warning here was folded
		# into that site, which now covers this route and the analytic one alike
		# -- a #308 coverage study shows the band under-covers in `p >= NT`, even
		# when the selected support is low-dimensional. Fixed-p (`p < NT`)
		# likewise leaves `targets` NULL.
		targets <- NULL
		cell_targets <- NULL
		a_att <- NULL
		if (p >= N * T_ && is_fetwfe) {
			A <- genFullInvFusionTransformMat(
				first_inds = first_inds,
				T = T_,
				G = G,
				d = x$d,
				num_treats = num_treats,
				fusion_structure = x$fusion_structure,
				d_inv_treat = x$internal$d_inv_treat
			)
			a_beta_mat <- matrix(0, p, K)
			a_beta_mat[treat_inds, ] <- t(psi_tes_mat)
			targets <- crossprod(A, a_beta_mat) # p x K full theta-space directions
			# Per-cell full theta-space directions (#309): cell_targets[, j] =
			# A' e_{treat_inds[j]}, the direction whose debiased value is the
			# desparsified per-cohort-time effect tau_db_j. Only the event_study
			# propensity channel needs them (its Sigma_2 must be desparsified too).
			if (identical(family, "event_study")) {
				E_cells <- matrix(0, p, num_treats)
				E_cells[cbind(treat_inds, seq_len(num_treats))] <- 1
				cell_targets <- crossprod(A, E_cells) # p x num_treats
			}
			# Overall-ATT theta-space direction (cohort_probs-weighted), the direction
			# the shared CV penalty constant is selected on (#295 D2: one lambda_c for
			# point + band). Built via the shared `.build_att_beta_direction()` -- the
			# SAME construction debiasedATT() uses (R/debiased_att.R), now
			# single-sourced -- so the CV'd constant, hence the band center, matches
			# debiasedATT() under `lambda_c = "cv"`, including for scattered
			# (non-consecutive) adoption, which #318 made debiasedATT() support (#323).
			a_beta_att <- .build_att_beta_direction(
				first_inds = first_inds,
				num_treats = num_treats,
				G = G,
				p = p,
				treat_inds = treat_inds,
				cohort_probs = x$cohort_probs
			)
			a_att <- as.numeric(crossprod(A, a_beta_att))
		}
		# event_study carries the non-zero cohort-probability (propensity)
		# variance channel Sigma_2: build the SAME per-effect Jacobian list the
		# analytic path uses (Step 10 below) so the bootstrap propensity IF and the
		# analytic Sigma_2 are provably consistent. NULL for the other families
		# (Sigma_2 = 0), which keeps their bootstrap byte-identical to Phase 1/2.
		# Empty selected support (`d_inv_treat_sel = NULL`) is reachable ONLY via the
		# #304 high-dim-bootstrap fall-through; there the propensity channel uses the
		# debiased `j_cells` / `A_db` (below), NOT this `J_list`, so skip the build
		# (it would otherwise crash on `ncol(NULL)` in `.build_j_list_for_family`).
		J_list <- if (
			identical(family, "event_study") &&
				length(sel_treat_inds_shifted) > 0L
		) {
			.build_j_list_for_family(
				family = family,
				K = K,
				G = G,
				T = T_,
				cohort_offsets_int = cohort_offsets_int,
				first_inds = first_inds,
				cohort_probs_overall = cohort_probs_overall,
				d_inv_treat_sel = d_inv_treat_sel
			)
		} else {
			NULL
		}
		# Cell-space cohort-weight Jacobians (#309): the SAME coefficients as J_list
		# but on the identity per-cell map (`d_inv_treat_sel = I`), so the high-dim
		# propensity channel can re-pool the debiased per-cell effects as
		# A_db[, k] = j_cells[[k]] %*% tau_db. Only built for high-dim event_study
		# (cell_targets non-NULL); NULL otherwise -> fixed-p post-selection path.
		j_cells <- if (
			identical(family, "event_study") && !is.null(cell_targets)
		) {
			.build_j_list_for_family(
				family = family,
				K = K,
				G = G,
				T = T_,
				cohort_offsets_int = cohort_offsets_int,
				first_inds = first_inds,
				cohort_probs_overall = cohort_probs_overall,
				d_inv_treat_sel = diag(num_treats)
			)
		} else {
			NULL
		}
		return(.simultaneous_cis_bootstrap(
			family = family,
			alpha = alpha,
			B = B,
			seed = seed,
			multiplier = multiplier,
			lambda_c = lambda_c,
			riesz_max_iter = riesz_max_iter,
			riesz_tol = riesz_tol,
			cv_time_budget = cv_time_budget,
			X_final = X_final,
			y_final = y_final,
			N = N,
			T = T_,
			treat_inds = treat_inds,
			sel_feat_inds = sel_feat_inds,
			sel_treat_inds_shifted = sel_treat_inds_shifted,
			Psi = Psi,
			K = K,
			estimates = estimates,
			effect_labels = effect_labels,
			pointwise_crit = pointwise_crit,
			bonferroni_crit = bonferroni_crit,
			targets = targets,
			a_att = a_att,
			J_list = J_list,
			theta_sel = theta_sel,
			cohort_probs_overall = cohort_probs_overall,
			G = G,
			cell_targets = cell_targets,
			j_cells = j_cells,
			var_ref = var_ref,
			w2 = w2
		))
	}

	# --- 9. (analytic only) getGramInv() + (if cluster) the cluster-robust
	#        sandwich, reusing the eventStudy machinery. ---
	# Single-sourced across the accessors (#400). simultaneousCIs STOPs on a
	# singular selected-support Gram (the event-study / cohort-time accessors
	# degrade to NA instead) -- the one genuine policy difference, carried by
	# `on_singular`. The NA/`sel_treat_inds_shifted` sentinel mapping the inline
	# form used only gated optional `stopifnot`s in getGramInv, never `gram_inv`.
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
		stop_message = .SINGULAR_GRAM_ANALYTIC_STOP_MSG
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

	# --- 10. Sigma_2: per-effect Jacobian list. The cohort-probability piece
	#         is non-zero only when an effect pools across cohorts (its valid
	#         set V_k has more than one cohort). ---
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

	# --- 11. Combine + critical value. ---
	stage11 <- if (is_indep || !identical(se_type, "conservative")) {
		.simultaneous_cis_analytic_gaussian(
			Sigma_1 = Sigma_1,
			Sigma_2 = Sigma_2,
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

	# --- 12. Assemble the K-row $ci data frame + result. ---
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

#' @title Analytic tight Gaussian stage-11 band calculation
#' @description Combines `Sigma_1 + Sigma_2` and computes per-effect standard
#'   errors, the simultaneous max-T critical value via `mvtnorm::qmvnorm()`,
#'   and single-step max-T adjusted p-values for the tight Gaussian branch
#'   (`default` / `cluster` / `indep_counts`) of `.simultaneous_cis_impl()`.
#' @param Sigma_1 Numeric `K x K` regression-coefficient joint covariance
#'   matrix from `.assemble_joint_cov_var1()`.
#' @param Sigma_2 Numeric `K x K` cohort-probability joint covariance matrix
#'   from `.assemble_joint_cov_var2()`.
#' @param estimates Numeric vector of length `K`; family point estimates.
#' @param K Positive integer scalar; number of effects in the family.
#' @param alpha Numeric scalar significance level in `(0, 1)`.
#' @param pointwise_crit Numeric scalar pointwise normal critical value
#'   `qnorm(1 - alpha / 2)`.
#' @param var_ref Non-negative numeric scalar scale reference passed to
#'   `.band_nondegenerate()`.
#' @param w2 Positive numeric vector of length `K`; per-effect squared
#'   contrast weights passed to `.band_nondegenerate()`.
#' @return Named list `list(ses = ses, crit = crit, adjusted_p_values = adjusted_p_values)`
#'   where `ses` and `adjusted_p_values` are numeric vectors of length `K` and
#'   `crit` is a numeric scalar.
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
	w2
) {
	# Tight Gaussian (default / cluster / indep): Sigma = Sigma_1 + Sigma_2.
	Sigma <- Sigma_1 + Sigma_2
	# Floored with the #470 diagnostic. Under `se_type = "cluster"` this
	# floor provably cannot bind -- `.assemble_joint_cov_var1()` and
	# `.assemble_joint_cov_var2()` have both already floored their own
	# diagonals, so the sum is exactly non-negative -- and it is the
	# MODEL-BASED path, where `.assemble_joint_cov_var1()` takes its
	# `else` branch and floors nothing, that it exists for.
	ses <- sqrt(.floor_variance_diag(
		diag(Sigma),
		"simultaneous_cis_impl/Sigma"
	))

	# Effects `.band_nondegenerate()` classes degenerate are kept out of the
	# correlation matrix (cov2cor() needs positive diagonal entries), so
	# the simultaneous critical value is computed over the non-degenerate
	# sub-family.
	nondeg <- .band_nondegenerate(diag(Sigma), var_ref, w2)
	if (sum(nondeg) <= 1L) {
		# Zero or one non-degenerate effect: no joint correlation to
		# integrate; the per-effect critical value is exact, and the
		# single-step max-T adjusted p-value reduces to the pointwise Wald
		# p-value for the lone non-degenerate effect (NA for degenerate ones).
		crit <- pointwise_crit
		adjusted_p_values <- rep(NA_real_, K)
		nd_one <- which(nondeg)
		if (length(nd_one) == 1L) {
			adjusted_p_values[nd_one] <- 2 *
				stats::pnorm(-abs(estimates[nd_one] / ses[nd_one]))
		}
	} else {
		Sigma_nd <- Sigma[nondeg, nondeg, drop = FALSE]
		# Numerical-instability guard around cov2cor().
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
		if (!requireNamespace("mvtnorm", quietly = TRUE)) {
			stop(
				"simultaneousCIs(): the `mvtnorm` package is required for ",
				"K > 1. Install it with `install.packages(\"mvtnorm\")`.",
				call. = FALSE
			)
		}
		# Paper grounding: Theorem 6.4(c') tight
		# Gaussianity (Faletto 2025) gives the joint
		# Z = sqrt(N) * (theta_hat - theta_0) -> N(0, V); the simultaneous
		# (1 - alpha) critical value is the (1 - alpha) quantile of
		# max_k |Z_k / sqrt(V_kk)|, computed by mvtnorm::qmvnorm() over the
		# correlation matrix cov2cor(V) (Hothorn, Bretz, Westfall 2008).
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
			# Single-step max-T adjusted p-values over the non-degenerate
			# sub-family, in the same RNG-protected region.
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
		# Clamp to the exact bounds on the max-T quantile, the pointwise
		# critical value and the Bonferroni one over the non-degenerate
		# effects: the duals of `.maxt_adjusted_p_nd()`'s bounds, so the
		# band and the adjusted p-values stay duals (#551). Fall back to
		# the conservative Bonferroni critical value if qmvnorm() returns a
		# non-finite or negative quantile so the band never becomes NA or
		# anti-conservative.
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

#' @title Analytic conservative Cauchy-Schwarz Bonferroni stage-11 fallback
#' @description Computes Cauchy-Schwarz conservative standard errors,
#'   Bonferroni critical value, and Bonferroni-adjusted p-values for the
#'   same-data `se_type = "conservative"` branch of `.simultaneous_cis_impl()`,
#'   and emits the fallback message.
#' @inheritParams .simultaneous_cis_analytic_gaussian
#' @param bonferroni_crit Numeric scalar Bonferroni critical value
#'   `qnorm(1 - alpha / (2 * K))`.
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
	w2
) {
	# Conservative same-data: the Cauchy-Schwarz upper bound does not
	# generalize to a K x K matrix. Fall back to Bonferroni-corrected
	# pointwise CIs on the conservative scalar SEs.
	# `v1` is floored with the #470 diagnostic: this branch is reached
	# only when `.assemble_joint_cov_var1()` is on its model-based
	# branch, which does not floor its own diagonal, so this is the only
	# floor standing between a broken invariant and an SE of exactly 0.
	v1 <- .floor_variance_diag(
		diag(Sigma_1),
		"simultaneous_cis_impl/Sigma_1"
	)
	# `v2` is deliberately left as bare `pmax()` with no diagnostic: it is a
	# structural no-op, because `.assemble_joint_cov_var2()` has already
	# floored this diagonal itself (numeric `out <- matrix(0, K, K)` filled
	# with `as.numeric()`), kept as defense in depth should that invariant
	# ever stop holding (#470). Note that if `.assemble_joint_cov_var2()`'s
	# floor is ever removed, this bare `pmax()` absorbs the negative value
	# and suppresses the #474 diagnostic (same silent-revert trade-off noted
	# on `.floor_cluster_quad_diag()` in `R/cluster_floor.R`).
	v2 <- pmax(diag(Sigma_2), 0)
	ses <- .cauchy_schwarz_se(v1, v2)
	crit <- if (K == 1L) pointwise_crit else bonferroni_crit
	# Bonferroni-adjusted p-values -- the dual of the Bonferroni band --
	# computed from the same Cauchy-Schwarz ses, and NA for the effects
	# `.band_nondegenerate()` classes degenerate on the variance bound
	# `ses^2` (see `.cauchy_schwarz_se()`).
	pw_cons <- ifelse(
		.band_nondegenerate(ses^2, var_ref, w2),
		2 * stats::pnorm(-abs(estimates / ses)),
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

# .maxt_adjusted_p_nd_core
#' @title Core single-step max-T adjusted p-values with integration diagnostics
#' @description Evaluates the single-step max-T adjusted p-values via
#'   `.mvtnorm_maxpts()`, `.mvtnorm_pval_abseps()`, and
#'   `.mvtnorm_pmvnorm_with_retry()`, returning the clamped adjusted p-values
#'   together with structured completion diagnostics for
#'   `.warn_mvtnorm_tolerance()`.
#' @inheritParams .maxt_adjusted_p_nd
#' @return A list with elements `adjusted_p_values`, `n_missed`,
#'   `n_tol_missed`, `max_error`, `worst_abseps`, `n_other_missed`,
#'   `other_msg`, and `any_retried`.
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

# .maxt_adjusted_p_nd
#' @title Single-step max-T multiplicity-adjusted p-values
#' @description Computes the single-step max-T (family-wise) adjusted p-value for
#'   each non-degenerate effect in a family, the dual of the simultaneous band's
#'   critical value (up to numerical integration error). Both are kept within
#'   their exact bounds: see the
#'   details below, and the critical-value clamp in
#'   `.simultaneous_cis_analytic_gaussian()`.
#'   For effect `k` with standardized
#'   statistic `z_k = estimate_k / se_k`, the adjusted p-value is
#'   `1 - P(max_j |Z_j| <= |z_k|)` for `Z ~ N(0, rho)`, evaluated via
#'   `mvtnorm::pmvnorm()` over the **same** non-degenerate correlation matrix the
#'   band uses (Hothorn, Bretz & Westfall 2008; `multcomp`-style single step).
#' @param estimates Numeric vector of length `K`; the family's point estimates.
#' @param ses Numeric vector of length `K`; the per-effect standard errors
#'   (`sqrt(diag(Sigma))`).
#' @param nondeg Logical vector of length `K`; `TRUE` for the effects
#'   `.band_nondegenerate()` classes non-degenerate, with `sum(nondeg) >= 2`.
#' @param rho The `sum(nondeg) x sum(nondeg)` correlation matrix
#'   `cov2cor(Sigma[nondeg, nondeg])` (the band's `rho`).
#' @return Numeric vector of length `K`: the adjusted p-value for each
#'   non-degenerate effect, `NA_real_` for degenerate effects.
#' @details Must be called inside the caller's `.Random.seed` save/restore region
#'   (each effect resets `set.seed(1L)` before `mvtnorm::GenzBretz()`).
#'   `.simultaneous_cis_analytic_gaussian()` calls `.maxt_adjusted_p_nd_core()`
#'   directly so any `fetwfe_mvtnorm_tolerance` warning fires once outside
#'   `.with_preserved_rng()` rather than inside it. Integration budget, adaptive
#'   tolerance, retry, and warning emission are single-sourced in
#'   `.mvtnorm_maxpts()`, `.mvtnorm_pval_abseps()`,
#'   `.mvtnorm_pmvnorm_with_retry()`, and `.warn_mvtnorm_tolerance()` (see
#'   "Numerical integration" in [simultaneousCIs()]). Each value is clamped to
#'   `[p_k, min(1, m * p_k)]`, where `p_k = 2 * pnorm(-|z_k|)` is the effect's
#'   pointwise p-value and `m = sum(nondeg)`. Both ends are exact bounds for any
#'   correlation matrix: the event `max_j |Z_j| >= |z_k|` contains
#'   `|Z_k| >= |z_k|` (the floor), and is the union of the `m` events
#'   `|Z_j| >= |z_k|`, each of probability `p_k` (the cap). The clamp absorbs the
#'   quasi-Monte-Carlo integration error, which can carry the estimate past
#'   either bound where it is small, and the cancellation of `1 - pmvnorm()` to
#'   exactly 0 at large `|z_k|` (#551).
#' @keywords internal
#' @noRd
.maxt_adjusted_p_nd <- function(estimates, ses, nondeg, rho) {
	core <- .maxt_adjusted_p_nd_core(estimates, ses, nondeg, rho)
	if (core$n_missed > 0L) {
		.warn_mvtnorm_tolerance(
			crit_diag = list(missed = FALSE),
			pval_diag = core,
			m = length(which(nondeg))
		)
	}
	core$adjusted_p_values
}

# .band_nondegenerate
#' @title Which effects of a band's family are non-degenerate
#' @description An effect is non-degenerate when its variance per unit of
#'   squared contrast weight, `v / w2`, exceeds `.Machine$double.eps` times the
#'   larger of the family's largest such variance and the reference `v_ref`.
#'
#'   Everything the band hands this rule is in the response's squared units:
#'   `diag(Sigma_1 + Sigma_2)` on the tight branch, the squared Cauchy-Schwarz
#'   standard errors on the conservative branch, and the column sums of squares
#'   in `.simultaneous_bootstrap_crit()`. The reference
#'   `.simultaneous_cis_impl()` builds, the square of `.bridge_response_scale()`'s
#'   scale over `N * T`, is in those units too, so the classification does not
#'   depend on the response's units (#489). Dividing by `w2` keeps it from
#'   depending on the scale of a contrast's weights either (#501).
#'
#'   Paper: Remark `nondegeneracy.remark`.
#' @param v Numeric vector; the family's effect variances, or a common positive
#'   multiple of them.
#' @param v_ref Numeric scalar; the reference variance, on the same scale as
#'   `v`.
#' @param w2 Numeric vector the length of `v`, or a scalar; each effect's
#'   squared contrast-row norm. An effect whose `w2` is 0 is degenerate.
#' @return Logical vector the length of `v`; `TRUE` for a non-degenerate
#'   effect.
#' @keywords internal
#' @noRd
.band_nondegenerate <- function(v, v_ref, w2) {
	v_unit <- v / w2
	v_unit[w2 == 0] <- 0
	v_unit > .Machine$double.eps * max(v_unit, v_ref)
}

# .cauchy_schwarz_se
#' @title Conservative (Cauchy-Schwarz) combined standard error
#' @description Combines the two per-effect variance components into the
#'   conservative standard error used by the conservative fallback band:
#'   `v1` is the first-order / OLS-sandwich term (`diag(Sigma_1)`) and `v2` is
#'   the cohort-probability term (`diag(Sigma_2)`). With the cross-covariance
#'   left unrestricted, the Cauchy-Schwarz upper bound on
#'   `Var(component_1 + component_2)` is `v1 + v2 + 2 * sqrt(v1 * v2)`, whose
#'   square root equals `sqrt(v1) + sqrt(v2)` (the sum of the two component
#'   SEs). This is the per-effect band analog of the conservative overall-ATT
#'   SE assembled in `getTeResults*()`.
#' @param v1 Numeric vector (length `K`, entries `>= 0`); the first variance
#'   component per effect (`diag(Sigma_1)`).
#' @param v2 Numeric vector (length `K`, entries `>= 0`); the second variance
#'   component per effect (`diag(Sigma_2)`).
#' @return Numeric vector (length `K`): the conservative combined SE per effect,
#'   `sqrt(v1 + v2 + 2 * sqrt(v1 * v2))` (equivalently `sqrt(v1) + sqrt(v2)`).
#' @keywords internal
#' @noRd
.cauchy_schwarz_se <- function(v1, v2) {
	sqrt(v1 + v2 + 2 * sqrt(v1 * v2))
}

#' @title Assemble a `simultaneous_cis` result object
#' @description Single-sources the shared out-list schema of the three
#'   `simultaneous_cis` assembly sites: the normal analytic return and the
#'   degenerate all-zero early return in `.simultaneous_cis_impl()`, and the
#'   bootstrap return in `R/simultaneous_bootstrap.R`. All three carry the same
#'   eight core fields; the bootstrap path additionally passes `extras`
#'   (`method`/`B`/`seed`/`multiplier`/`regime`) and appends its high-dim
#'   diagnostics AFTER this call. Keeping the schema single-sourced keeps the
#'   analytic and bootstrap objects aligned for `print`/`tidy`/`plot` (#401
#'   item 6).
#' @param ci The per-effect CI data frame.
#' @param adjusted_p_values Numeric vector (length `K`) of adjusted p-values.
#' @param critical_value,pointwise_critical_value,bonferroni_critical_value
#'   Numeric scalars; the simultaneous, pointwise, and Bonferroni critical
#'   values.
#' @param family Character; the CI family.
#' @param alpha Numeric; the significance level.
#' @param K Integer; the number of effects.
#' @param extras Named list of fields appended after the core eight (e.g. the
#'   bootstrap `method`/`B`/`seed`/`multiplier`/`regime`). Default empty.
#' @return A list with class `"simultaneous_cis"`.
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

#' @title Fit a simultaneous band for one CI family (quiet-by-default, fault-tolerant)
#' @description Single-sources the band-attach skeleton shared by the two
#'   fit-time band helpers: `.apply_simultaneous_catt_band()` (cohort family,
#'   this file) and `.event_study_simultaneous_bounds()` (`R/event_study.R`,
#'   event-study family). Calls the #192 worker under `suppressMessages()` and
#'   a `tryCatch()` that degrades to `NULL`, then defensively checks the row
#'   count. The `warn_degenerate_highdim = FALSE` silence policy (#304) -- keep
#'   the high-dim degenerate notice a `message()` the user only gets by calling
#'   `simultaneousCIs()` / `eventStudy()` directly -- is the lockstep concern
#'   single-sourced here (#401 item 7). Each caller keeps its own specifics (the
#'   cohort `has_valid_ses` guard; the event-study `NA`-masking).
#' @details **The #304 lockstep does not extend to #433.** The two callers
#'   choose differently on the post-selection-fallback warning: the fit-time
#'   precompute stays silent (fitting must not chatter), while
#'   `.event_study_simultaneous_bounds()` opts in, because a direct
#'   `eventStudy()` call hands a user an under-covering band programmatically
#'   and is row 4 of issue #433's own table. That is why
#'   `warn_highdim_postselection` is a **parameter** here rather than a
#'   hardcoded `FALSE` like its #304 sibling; `print()` / `summary()` /
#'   `plot()`, which reach `eventStudy()` internally, muffle the resulting
#'   classed condition at their own call sites via `.event_study_quiet()`.
#' @details **The #433 condition is deferred past the `tryCatch()`, and that is
#'   a correctness requirement rather than tidiness.** Signaling it inside the
#'   protected region makes `options(warn = 2)` convert it to an error that the
#'   `error = function(e) NULL` handler swallows, so the band degrades to
#'   `NULL` and `eventStudy()` silently returns the POINTWISE interval under a
#'   `[simultaneous 95% CI]` header -- narrower, so it over-rejects, with no
#'   condition of any kind raised. The body captures the condition with a
#'   class-keyed `withCallingHandlers()` and re-raises it after the
#'   `tryCatch()`, before either `NULL` return, which preserves the
#'   warn-then-degrade shape and leaves `.event_study_quiet()`'s muffle
#'   working. Pinned by
#'   `tests/testthat/test-highdim-postselection-band-warning-433.R`.
#' @details **Deferred conditions (#433, #470, #474, #579).** Alongside
#'   `fetwfe_highdim_postselection_band`, this helper defers the variance-floor
#'   conditions raised by `.floor_cluster_quad_diag()`,
#'   `.floor_variance_diag()`, and `.floor_cohort_prob_var()`
#'   (`fetwfe_negative_variance_floored` and
#'   `fetwfe_negative_variance_catastrophic`) as well as
#'   `fetwfe_mvtnorm_tolerance` (signaled by `.warn_mvtnorm_tolerance()` when
#'   `mvtnorm` integration misses tolerance). Each warning class is
#'   captured and muffled by a class-keyed `withCallingHandlers()` inside the
#'   `tryCatch()` and re-raised below it so `options(warn = 2)` cannot convert
#'   it into a swallowed error that silently degrades simultaneous bands to
#'   pointwise. `fetwfe_negative_variance_catastrophic` is captured by a
#'   class-specific `tryCatch()` handler that returns `NULL` and re-raised with
#'   `stop()`, so a broken PSD invariant fails loudly rather than degrading; an
#'   ordinary error still degrades to `NULL`. `.event_study_quiet()` muffles
#'   only `fetwfe_highdim_postselection_band`, so the variance-floor and
#'   `fetwfe_mvtnorm_tolerance` conditions surface on `eventStudy()`, `print()`,
#'   `summary()`, `plot()`, and fit-time cohort routes. **This block owns the
#'   deferral inventory**; `R/cluster_floor.R` and
#'   `.apply_simultaneous_catt_band()` point here rather than restating it.
#' @details **The re-raise ORDER is load-bearing: `stop(fatal)` comes first,
#'   so a catastrophic #470 condition supersedes pending warnings.**
#'   Re-raising a warning first hands a `tryCatch(warning = )` caller a warning
#'   and never reaches `stop(fatal)`, and gives a `warn = 2` caller the wrong
#'   error. Pending warnings (`fetwfe_highdim_postselection_band`,
#'   `fetwfe_negative_variance_floored`, and `fetwfe_mvtnorm_tolerance`) are
#'   re-raised in order after `stop(fatal)` and before either `NULL` return.
#' @param x A fully-classed estimator object.
#' @param family Character; `"cohort"` or `"event_study"`.
#' @param alpha Numeric; the significance level.
#' @param expected_rows Integer; the row count `sci$ci` must have to be usable
#'   (`nrow(x$catt_df)` for cohort, `length(estimates)` for event study); a
#'   mismatch returns `NULL`.
#' @param warn_highdim_postselection Logical; forwarded to the worker as the
#'   severity of the `p >= NT` post-selection-fallback warning (#433). **The
#'   `FALSE` default is load-bearing, not a style choice**:
#'   `tests/testthat/test-degenerate-band-policy-429.R` calls this helper
#'   positionally with four arguments inside `expect_no_warning()`, so flipping
#'   the default silently changes what that test asserts. Do not "tidy" it to
#'   match the worker's `TRUE`; the worker is loud by default on purpose, and
#'   this helper is the door every internal route comes through.
#' @param warn_caller Character; the public function name the #433 message is
#'   prefixed with, forwarded to the worker. Declared AFTER
#'   `warn_highdim_postselection` on purpose: `test-degenerate-band-policy-429.R`
#'   calls this helper with four positional arguments, so only appending is
#'   safe. The `"simultaneousCIs()"` default is inert while
#'   `warn_highdim_postselection` is `FALSE`.
#' @return A list `list(ci_low, ci_high, adjusted_p_values)`, or `NULL` to fall
#'   back to pointwise.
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
	# The #433 condition is CAPTURED here and re-raised below, OUTSIDE the
	# `tryCatch(error = )`. Signaling it inside is a wrong-answer bug under
	# `options(warn = 2)`: R converts the warning to an error, that error is
	# raised inside the protected region, `sci` comes back NULL, and
	# `.event_study_simultaneous_bounds()` falls through to the POINTWISE
	# bounds -- so `eventStudy()` returns a narrower interval under a
	# `[simultaneous 95% CI]` header with no error, no warning and no message.
	# Measured on a p = 356 / N*T = 300 betwfe fit: ci_low moved from the
	# simultaneous (0, 0.8358, 1.4812, 4.3304) to the pointwise
	# (0, 0.9868, 1.6653, 4.4265), i.e. a silent over-rejection.
	#
	# The handler is keyed on the class, so no other condition is intercepted
	# and no error is muffled; the re-raise is a plain `warning(<condition>)`,
	# so the class survives and `.event_study_quiet()`'s outer calling handler
	# still muffles it -- including under `warn = 2`, where a muffle beats the
	# conversion. Under `warn = 2` an UNmuffled call now errors, which is the
	# semantics the user asked for.
	#
	# The #470 conditions ride the same mechanism, for the same reason: the
	# variance-floor warning would be converted by `warn = 2` and swallowed
	# here, and the catastrophic tier would be swallowed outright, so a fit
	# built on a broken PSD invariant would return the POINTWISE band under a
	# simultaneous header -- the identical wrong-answer shape. A list rather
	# than a single slot for the warnings, because nothing guarantees at most
	# one firing per invocation and the cost of being wrong is a lost warning.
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
		# CAPTURED here, NOT re-raised here. The capture is the mechanism.
		# `stop(e)` from inside this handler does NOT escape this `tryCatch()`:
		# the sibling `error = function(e) NULL` below is still established and
		# catches it on the way out, so the band degrades to NULL exactly as it
		# would have without the handler. Measured on both trees. Handler
		# ORDER decides which handler runs; it has nothing to do with whether
		# the error escapes, so do not write a comment here claiming it does.
		fetwfe_negative_variance_catastrophic = function(e) {
			fatal <<- e
			NULL
		},
		error = function(e) NULL
	)
	# Re-raised BEFORE the two NULL returns, so the warn-then-degrade shape is
	# preserved for the DEGRADING case: a call that warned at step 7b and then
	# hit the singular-Gram `stop()` at step 9 still warns AND still degrades
	# to pointwise, as it did before this deferral. It is NOT preserved for
	# warn-then-**stop**, and that is deliberate -- see the `@details` block.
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

#' @title Recompute a fit's cohort-family CIs as simultaneous bands (fit-time)
#' @description Internal helper for the `ci_type = "simultaneous"` default
#'   (#197). Calls the #192 worker `.simultaneous_cis_impl()` for the cohort
#'   family and returns the simultaneous lower/upper bounds aligned to the
#'   fit's `catt_df` cohort row order. Degrades gracefully: when standard
#'   errors are unavailable (`calc_ses = FALSE`), the family is degenerate, or
#'   fewer than two effects have positive variance (`sum(nondeg) <= 1`, which
#'   includes but is not limited to `K = 1`), the worker returns bounds equal to
#'   the existing pointwise bounds (no widening) and any error short-circuits to
#'   `NULL` (leave `catt_df` unchanged).
#' @param x A fully-classed `fetwfe`/`fetwfe_etwfe`/`betwfe`/`twfeCovs` object.
#' @param alpha Numeric; the alpha the fit's `catt_df` was built at (`x$alpha`
#'   for all four classes; twfeCovs gained an `alpha` slot in #204). Passed
#'   explicitly so all four callers agree.
#' @param has_valid_ses Logical; `res$calc_ses` from the core (read off the
#'   classed object by the caller).
#' @return A list with elements `ci_low`, `ci_high`, and `adjusted_p_values`
#'   (numeric vectors of length `G`, aligned to `x$catt_df` cohort order), or
#'   `NULL` to signal "leave `catt_df` unchanged".
#' @keywords internal
#' @noRd
.apply_simultaneous_catt_band <- function(x, alpha, has_valid_ses) {
	# If no valid SEs, nothing to widen -> leave the pointwise bounds (which
	# are NA / 0 in this case) untouched.
	if (!isTRUE(has_valid_ses)) {
		return(NULL)
	}
	# Cohort family. Positional alignment: `.build_psi_tes_for_family(family =
	# "cohort")` iterates g = 1:G in cohort-block order, the same order
	# `getCohortATTsFinal()` builds `catt_df`, so `sci$ci` is already
	# row-aligned to `catt_df`. This call site silences the worker's advisory
	# output by three mechanisms (`suppressMessages()` and
	# `warn_degenerate_highdim = FALSE` in `.fit_band_for_family()`, plus
	# `warn_highdim_postselection = FALSE` below). Silence is a per-caller
	# choice (`R/event_study.R` passes TRUE for the third), so any fourth
	# advisory mechanism belongs here; deferred diagnostic conditions (variance
	# floors and `fetwfe_mvtnorm_tolerance`) still propagate per
	# `.fit_band_for_family()`'s `@details`.
	.fit_band_for_family(
		x,
		"cohort",
		alpha,
		nrow(x$catt_df),
		warn_highdim_postselection = FALSE
	)
}

#' @title Apply the fit's `ci_type` to its cohort-family bounds (fit-time)
#' @description Internal finalizer for the `ci_type` default (#197). Given a
#'   fully-classed estimator object, if `ci_type == "simultaneous"` it
#'   overwrites `catt_df`'s `ci_low`/`ci_high` with the cohort-family
#'   simultaneous band (via `.apply_simultaneous_catt_band()`), re-validates,
#'   and returns the updated object. For `ci_type == "pointwise"` (or when the
#'   band degrades to `NULL`) it is a no-op pass-through. Hoisted out of the
#'   four entry-point tails to avoid a 4-site copy (WORKFLOW_LESSONS section 14).
#'
#'   It also **records the outcome**, not only applies it (#460): the returned
#'   object's `catt_band_applied` slot says whether the overwrite happened.
#'   Before #460 the only thing downstream could read was `ci_type`, which
#'   records what the user asked for and is left untouched when the band comes
#'   back `NULL` -- so a fit whose band degraded rendered a `simultaneous`
#'   header over bounds that are not a simultaneous band. The reader at the
#'   other end is `.band_label()` (`R/class_helpers.R`), which labels the CATT
#'   preview header from this slot.
#' @param out A fully-classed `fetwfe`/`fetwfe_etwfe`/`betwfe`/`twfeCovs` object.
#' @param alpha Numeric; the alpha the fit used (read from the fit's `alpha` slot).
#' @return `out` with `catt_df` bounds overwritten when simultaneous, else
#'   `out` unchanged; in both cases carrying `catt_band_applied` reflecting
#'   whether the overwrite happened.
#' @keywords internal
#' @noRd
.finalize_ci_type <- function(out, alpha) {
	if (!identical(out$ci_type, "simultaneous")) {
		return(out)
	}
	band <- .apply_simultaneous_catt_band(
		out,
		alpha = alpha,
		has_valid_ses = out$calc_ses
	)
	if (!is.null(band)) {
		# Overwrite the two interval-bound columns AND p_value with the
		# simultaneous-band duals: under ci_type = "simultaneous" the p_value
		# becomes the single-step max-T multiplicity-adjusted p-value that
		# matches the band (#200). se / selected / estimate are untouched.
		# (The catt_df S3 layer only intercepts the OLD Title-Case names;
		# ci_low / ci_high / p_value fall through to `$<-.data.frame`.)
		cd <- out$catt_df
		cd$ci_low <- band$ci_low
		cd$ci_high <- band$ci_high
		cd$p_value <- band$adjusted_p_values
		out$catt_df <- cd
		# #460: the positive signal. Nothing here sets it back to FALSE --
		# the out-list literal in `.assemble_ols_estimator()` /
		# `.assemble_bridge_estimator()` already did, on every path including
		# the `ci_type != "simultaneous"` early return above.
		out$catt_band_applied <- TRUE
	}
	# Re-validate the final object (defense-in-depth; the ci_type slot + the
	# widened-band contract C9/C10 are now in place). `.assert_estimator_object()`
	# is class-dispatched off `out`, so no per-class name is hardcoded here.
	.assert_estimator_object(out)
	out
}

#' @title Build the K x num_treats psi_tes contrast matrix for a family
#' @description Row `k` of the returned matrix is the contrast on the
#'   per-`(g, t)` treatment-effect vector (`beta_hat[treat_inds]`) that defines
#'   effect `k`. The point estimate for effect `k` is
#'   `psi_tes_mat[k, ] %*% tes`.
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
		# Effect g = cohort g's ATT = mean(tes over cohort g's block).
		# ORDER-INVARIANT (#258): rows are built in g = 1:G order, matching
		# getCohortATTsFinal()'s catt_df row order, so
		# .apply_simultaneous_catt_band() can positionally row-bind the resulting
		# band to catt_df. Do NOT reorder without making that binding label-based.
		psi_tes <- matrix(0, nrow = G, ncol = num_treats)
		for (g in 1:G) {
			block <- .cohort_block_inds(g, G, first_inds, num_treats)
			psi_tes[g, block] <- 1 / length(block)
		}
		return(psi_tes)
	}

	if (family == "all_post_treatment") {
		# One effect per (g, t) cell: the identity contrast.
		return(diag(num_treats))
	}

	# family == "event_study": one effect per event time `.reached_event_times()`
	# returns. Effect e pools the cells (g, e) over the valid cohort set V_e,
	# with cohort-size weights.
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
		if (S_V <= 0) {
			next
		}
		weights_Ve <- probs_Ve / S_V
		for (j in seq_along(V_e)) {
			psi_tes[kk, first_inds[V_e[j]] + e] <- weights_Ve[j]
		}
	}
	psi_tes
}

#' @title Build the per-effect Jacobian list for a family's Sigma_2 block
#' @description Returns a length-K list of per-effect cohort-weight Jacobians
#'   (via `.build_jacobian()`), matching each family's valid cohort set. Only
#'   `family = "event_study"` produces non-zero Jacobians; the cohort and
#'   all-post-treatment families have no cohort-probability weighting in a
#'   single effect, so their Jacobians (and hence `Sigma_2`) are zero. For
#'   `family = "custom"`, `Sigma_2` is set to zero on the assumption that the
#'   user's contrasts operate directly on the fixed per-cell effects; note this
#'   is anti-conservative (not conservative) for a contrast that pools across
#'   cohorts in a probability-weighted way, which does carry cohort-probability
#'   variance.
#' @param family,K,G,T,cohort_offsets_int,first_inds,cohort_probs_overall,d_inv_treat_sel
#'   See `.simultaneous_cis_impl()`.
#' @return A length-K list of numeric matrices (each `G x ncol(d_inv_treat_sel)`).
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

	# cohort / all_post_treatment / custom: no per-effect cohort-probability
	# weighting -> Sigma_2 = 0. A single cohort's own ATT (cohort family) and a
	# single (g, t) cell (all_post_treatment) do not depend on the estimated
	# cohort probabilities; custom contrasts operate on the fixed per-cell
	# effects. (Mirrors getCohortATTsFinal(), whose per-cohort SEs carry no
	# var_2 term.)
	rep(list(zero_jac), K)
}

#' @title Build the `effect` column labels for a family
#' @param family,K,G,T,cohort_offsets_int See `.simultaneous_cis_impl()`.
#' @param cohort_labels The cohort family labels cohort `g` `"Cohort "` plus
#'   `cohort_labels[g]`, or, when `cohort_labels` is `NULL`, plus
#'   `cohort_offsets_int[g]`. Which of the two its caller passes is
#'   `.resolve_cohort_offsets_and_first_inds()`'s `cohort_labels` element.
#' @return A character vector of length `K`.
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
	# custom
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
#' @description Shared by `print.simultaneous_cis` and `print.debiased_att`: in
#'   the high-dimensional (`p >= NT`) regime, surfaces the coverage note (the
#'   scalar interval and the family-wise band are both validated in simulation) and
#'   the nodewise-direction diagnostics (the resolved `lambda_c` / `lambda_node`
#'   scale, the KKT feasibility certificate `||Sigma v - a||_inf <= lambda_node`,
#'   and convergence) that the documentation tells users to inspect. `x` carries
#'   `lambda_c` / `lambda_c_selection` / `lambda_node` / `feasibility` /
#'   `converged` (and, for the event-study propensity channel, `propensity_*`).
#' @param x A `simultaneous_cis` or `debiased_att` object in the high-dim regime.
#' @return `invisible(NULL)`; called for its `cat()` side effects.
#' @keywords internal
#' @noRd
.print_highdim_diagnostics <- function(x) {
	# The p >= NT overall-ATT interval (Theorem `debiased.highdim.thm`, #88) and
	# the family-wise *band* extension (Theorem `debiased.highdim.joint.thm`,
	# #105/#113, ~0.92 family-wise coverage over the event-study family) are both
	# validated near-nominally in simulation, so neither carries an experimental
	# flag. The nodewise diagnostics below flag per-fit feasibility either way.
	is_band <- inherits(x, "simultaneous_cis")
	if (is_band) {
		cat(
			"High-dimensional (p >= NT) desparsified band\n",
			"  [family-wise coverage validated near-nominally over the event-study\n",
			"  family in simulation; diagnostics below]\n",
			sep = ""
		)
	} else {
		cat(
			"High-dimensional (p >= NT) desparsified interval\n",
			"  [overall-ATT coverage validated near-nominally in simulation;\n",
			"  diagnostics below]\n",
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
	# KKT-feasible iff `||Sigma v - a||_inf <= lambda_node` to within the shared
	# `.riesz_feasible()` tolerance (the band's feasibility gate and the
	# per-fit feasibility warning use the same helper), so "K/K KKT-feasible" here means
	# "no feasibility warning fired".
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
			# same feasibility tolerance as the per-effect line above (via
			# `.riesz_feasible()`; the nodewise solver routinely binds the
			# constraint to ~1e-10, so a strict `<=` would report 0/K feasible
			# exactly when the band's gate fired no warning).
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
	# Two interval widths drawn together: the wider simultaneous band
	# (error bars) and the narrower pointwise band (thick line range), so the
	# family-wise vs per-effect coverage trade-off is visible. Bare column
	# names inside aes() are declared via utils::globalVariables() at the top
	# of this file (matches R/plot.R).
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
