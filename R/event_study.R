# Event-study aggregation and plotting for fetwfe / etwfe / betwfe.
# See vignettes/etwfe_betwfe_vignette.Rmd for usage.

# Bare column names referenced inside ggplot2::aes() in .plot_event_study()
# are intentional (NSE); declare them here so R CMD check doesn't emit a
# "no visible binding for global variable" NOTE.
utils::globalVariables(c("event_time", "estimate", "ci_low", "ci_high"))

#' Compute pooled event-time treatment-effect estimates
#'
#' @description
#' For a fitted object from `fetwfe()`, `etwfe()`, or `betwfe()`, computes the
#' pooled event-time treatment-effect estimates `tau_E(e)`, defined as
#' cohort-weighted averages of the cell-level treatment-effect estimates at
#' each post-treatment event time `e = t - g`, the number of periods since the
#' cohort's first treated period (`t` and `g` are periods, counted along the
#' sorted values of the time variable, so `e` counts periods whatever the
#' time coding). Weights are cohort-size weights: the sample's cohort shares,
#' as in `did::aggte(type = "dynamic")`, or the shares in `indep_counts` when
#' the fit was given them.
#'
#' Standard errors combine two terms, mirroring the package's existing
#' overall-ATT SE machinery: `var_1(e)` from regression-coefficient noise
#' (computed via the same `gram_inv` machinery the package uses for cohort
#' SEs, or the cluster-robust sandwich under `se_type = "cluster"`), and
#' `var_2(e)` from cohort-probability noise (analog of the existing
#' `getSecondVarTermOLS` / `getSecondVarTermDataApp` machinery, with the
#' multinomial Jacobian restricted to cohorts valid at event time `e`).
#' Combined as `sqrt(var_1 + var_2)` by default (asymptotically exact
#' when cohort probabilities are estimated by the package's default sample
#' proportions or another outcome-free influence-function propensity
#' estimator; shown in a revision of Faletto (2025) in preparation, see
#' `vignette("inference_vignette")`); the conservative Cauchy-Schwarz bound
#' `sqrt(var_1 + var_2 + 2 sqrt(var_1 * var_2))` is available via
#' `se_type = "conservative"` (the conservative variance that arXiv v4 of
#' Faletto 2025 proves for cohort weights estimated on the same data,
#' Theorems 6.4(c) and C.1(h)). When `indep_counts` was supplied at fit time, the tight
#' formula applies regardless of `se_type` (two-sample regime, Theorem 6.4(b)).
#'
#' @param x A fitted object of class `"fetwfe"`, `"fetwfe_etwfe"`, or `"betwfe"`.
#' @param alpha (Optional) Significance level for confidence intervals.
#'   Defaults to `x$alpha` (the alpha used at fit time).
#' @param ci_type (Optional) Character; one of `"simultaneous"` or
#'   `"pointwise"`, or `NULL` (default). Controls whether the returned
#'   `ci_low` / `ci_high` are the event-study-family simultaneous (family-wise,
#'   uniform) band or the per-event-time pointwise Wald intervals. `NULL`
#'   inherits the fit's stored `ci_type` (so a fit made with the default
#'   `ci_type = "simultaneous"` yields simultaneous event-study bands, which
#'   `print` / `summary` / `plot` then display). The
#'   `se` column is the same under both settings; the interval bounds, their
#'   critical-value multiplier, and the `p_value` differ (under
#'   `"simultaneous"` the `p_value` is the multiplicity-adjusted dual of
#'   the band, under `"pointwise"` the per-effect Wald p-value; #200).
#'
#'   **High-dimensional (`p >= NT`):** the `"simultaneous"` band here is the
#'   analytic post-selection band on the selected support (or `NA` bounds on a
#'   `gls = FALSE` fit), *not* the uniformly-valid desparsified band. For the
#'   valid high-dimensional event-study band call [simultaneousCIs()] with
#'   `family = "event_study"`, `method = "bootstrap"` (a desparsified
#'   multiplier bootstrap validated near-nominally in simulation; shown in a
#'   revision of Faletto (2025) in preparation, see
#'   `vignette("inference_vignette")`).
#'   Such a call **emits a warning**; see Details.
#' @details
#' **High-dimensional (`p >= NT`) bands warn.** When the returned
#' `"simultaneous"` bounds are the `p >= NT` post-selection fallback rather than
#' a uniformly-valid band -- which is every high-dimensional fit that reaches
#' the band at all, since this accessor always takes the analytic route -- the
#' call emits a warning naming the remedy (#433). A high-dimensional fit under
#' `ci_type = "pointwise"`, or one whose standard errors are unavailable, never
#' builds a simultaneous band and so does not warn. A #308 coverage study
#' measures the fallback band at roughly
#' 0.09 against 0.95 nominal, even when the selected support is low-dimensional.
#' The remedy is [simultaneousCIs()] with `family = "event_study"` and
#' `method = "bootstrap"` on a `fetwfe()` fit; no valid high-dimensional band
#' exists for the other estimators.
#'
#' The warning is the same classed condition [simultaneousCIs()] signals,
#' `"fetwfe_highdim_postselection_band"`, so it can be caught or muffled
#' precisely:
#'
#' \preformatted{
#' withCallingHandlers(
#'   eventStudy(fit),
#'   fetwfe_highdim_postselection_band = function(w) invokeRestart("muffleWarning")
#' )
#' }
#'
#' `print()`, `summary()`, and `plot()` call this function internally and muffle
#' that condition, so they do not repeat it on every render; `print()` and
#' `summary()` render a two-line caveat under their CATT preview instead, and
#' `plot()` renders none.
#'
#' **Numerical-integration tolerance warnings.** Under `ci_type = "simultaneous"`,
#' if any checked `mvtnorm` integration for the event-study band still misses
#' tolerance (see "Numerical integration" in [simultaneousCIs()]),
#' `eventStudy()` signals a classed `"fetwfe_mvtnorm_tolerance"` warning. That
#' warning becomes an error under `options(warn = 2)` and is **not** muffled by
#' `print()`, `summary()`, or `plot()`.
#' @return A data frame with class `c("eventStudy", "data.frame")` and
#'   columns:
#'   \describe{
#'     \item{event_time}{Integer; event time `e = t - g`, the number of
#'       periods since the cohort's first treated period, for each `e` from 0
#'       to `T - 2` that at least one cohort reaches, so the frame can have
#'       fewer than `T - 1` rows.}
#'     \item{n_cohorts}{Integer; number of cohorts contributing to the
#'       pooled estimate at event time `e`.}
#'     \item{estimate}{Numeric; the pooled event-time ATT estimate.}
#'     \item{se}{Numeric; combined standard error.}
#'     \item{ci_low, ci_high}{Numeric; lower and upper `1 - alpha`
#'       confidence-interval bounds following `ci_type` (defaulting to the
#'       fit's `ci_type`): the event-study-family simultaneous (family-wise)
#'       band under `"simultaneous"` (the default), or pointwise
#'       `1 - alpha` Wald bounds under `"pointwise"` (or when band construction
#'       degrades; see `attr(., "band_applied")` below). `NA` when `se` is `NA`,
#'       and `(estimate, estimate)` when `se` is `0`.}
#'     \item{p_value}{Numeric; follows `ci_type` (defaulting to the fit's
#'       `ci_type`). Under `"pointwise"` (or when band construction degrades),
#'       the two-sided Wald p-value (`2 * pnorm(-|estimate / se|)`); under
#'       `"simultaneous"` (the default), the multiplicity-adjusted
#'       (family-wise) p-value matching the simultaneous band (#200). `NA`
#'       when `se` is `0` or `NA`.}
#'   }
#'   The returned frame also carries the logical attribute
#'   `attr(., "band_applied")` (#460), `TRUE` when its `ci_low` / `ci_high` ARE
#'   the event-study-family simultaneous band and `FALSE` when they are the
#'   pointwise Wald bounds --- because the fit or the call asked for pointwise
#'   intervals, because standard errors were unavailable on the selected
#'   support, or because the band construction degraded. It is not the same
#'   question as the fit's `ci_type`, which records what was requested, nor as
#'   the fit's `catt_band_applied` slot, which answers it for the cohort family:
#'   the two families are built from different contrast matrices and fail
#'   independently, so one can be applied while the other is not. **It is an
#'   attribute rather than a slot because no slot could hold it.** This band is
#'   recomputed per call with that call's arguments, so one fit answers
#'   differently for different calls: on a fit carrying
#'   `catt_band_applied = TRUE`, `attr(eventStudy(fit), "band_applied")` is
#'   `TRUE` while `attr(eventStudy(fit, ci_type = "pointwise"), "band_applied")`
#'   is `FALSE`. Like the slot, it records only that the band was applied: `TRUE` does not imply the
#'   bounds are wider than the pointwise ones.
#'   Only post-treatment event times (`e >= 0`) are included; pre-treatment
#'   placebo periods would require an extended regression specification and
#'   are out of scope for this initial release.
#' @seealso [cohortStudy()] for the parallel per-cohort accessor;
#'   [cohortTimeATTs()] for the fully disaggregated per-(cohort, time) accessor.
#' @examples
#' \dontrun{
#'   coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
#'   dat <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   res <- fetwfeWithSimulatedData(dat)
#'   eventStudy(res)
#' }
#' @export
eventStudy <- function(x, alpha = NULL, ci_type = NULL) {
	if (
		inherits(x, "fetwfe") ||
			inherits(x, "fetwfe_etwfe") ||
			inherits(x, "betwfe")
	) {
		return(.event_study_core(x, alpha, ci_type))
	}
	.stop_unsupported_class(x, "eventStudy", c("fetwfe", "etwfe", "betwfe"))
}

#' Call `eventStudy()` without the high-dimensional post-selection band warning
#'
#' @description The three internal `eventStudy()` callers -- `print()`,
#'   `summary()`, and `plot(type = "event_study")`, via
#'   `.print_estimator_output()` / `.summary_estimator_output()` (`R/class_helpers.R`)
#'   and `.plot_event_study()` (`R/plot.R`) -- must not re-emit the #433
#'   `p >= NT` post-selection-fallback warning a direct `eventStudy()` call
#'   signals. A condition repeated on every render is exactly the noise the
#'   severity flag exists to prevent, and the interactive user is served instead
#'   by the caveat `print()` / `summary()` render under the CATT preview.
#'
#' @details **Why a condition class rather than an argument.** The flag cannot
#'   thread down from `eventStudy()`: it is an exported generic, and adding a
#'   parameter for internal bookkeeping would put it in the public API, which
#'   for a CRAN package is a one-way door. The alternative -- extracting an
#'   `.event_study_impl()` and threading a severity argument through it -- was
#'   built and works, and was rejected on two grounds: it defaults every
#'   internal caller to *silence*, so a future caller inherits silence unless
#'   someone opts in (the wrong direction for a warning whose whole point is
#'   that it was previously missing), and it touches six functions where this
#'   touches three call sites and one helper.
#'
#'   `withCallingHandlers()` rather than `tryCatch()`: the handler must muffle
#'   the warning and let the call *continue*, returning the same data frame a
#'   direct call returns. The condition object is **the same one** the worker
#'   signaled -- `.fit_band_for_family()` captures it (`pending <<- w`) and
#'   re-raises that identical object (`warning(pending)`); measured,
#'   `identical()` on the two is `TRUE`. What differs is the signaling *event*:
#'   the worker's signal is muffled inside that helper's `suppressMessages()` /
#'   `tryCatch(error = )` region, and the re-raise happens after the region ends
#'   -- see that helper's `@details` for why. So the signal this handler sees has
#'   passed through neither construct, even though the object it carries did. The muffle wins under `options(warn = 2)`, where it beats
#'   the conversion to an error, so `print()` on a high-dimensional fit does not
#'   become an error under warnings-as-errors.
#'
#'   **It muffles that one class and nothing else.** Every other condition --
#'   the #304 degenerate-band warning, anything a future change signals --
#'   propagates normally.
#'
#' @param x A fitted object of class `"fetwfe"`, `"fetwfe_etwfe"`, or `"betwfe"`.
#' @param ... Passed through to [eventStudy()] (`.plot_event_study()` passes
#'   `alpha`).
#' @return Whatever [eventStudy()] returns.
#' @keywords internal
#' @noRd
.event_study_quiet <- function(x, ...) {
	withCallingHandlers(
		eventStudy(x, ...),
		fetwfe_highdim_postselection_band = function(w) {
			invokeRestart("muffleWarning")
		}
	)
}

#' Resolve the effective `ci_type` for an `eventStudy()` call
#'
#' @description `NULL` inherits the fit's stored `ci_type` slot (or
#'   `"pointwise"` for older serialized objects with no `ci_type` slot); a non-`NULL` value is
#'   `match.arg`-validated and overrides for that call. Used by
#'   `.event_study_core()` (#197).
#' @keywords internal
#' @noRd
.resolve_event_study_ci_type <- function(x, ci_type) {
	if (is.null(ci_type)) {
		if (is.null(x$ci_type)) {
			"pointwise"
		} else {
			x$ci_type
		}
	} else {
		match.arg(ci_type, c("simultaneous", "pointwise"))
	}
}

#' Resolve cohort offsets and first-treatment-effect indices
#'
#' The package-wide cohort-offset resolver: **not** event-study-specific (despite
#' living in this file), it is used by `eventStudy()`, `cohortTimeATTs()`,
#' `simultaneousCIs()`, and `debiasedATT()` (#318). Wraps
#' `.derive_cohort_offsets_from_fit(x)` and the conditional dispatch between
#' `getFirstInds(G, T)` (the consecutive-cohort assumption, used as a fall-back
#' when `.derive_cohort_offsets_from_fit(x)` returns `NULL`) and
#' `getFirstIndsFromOffsets(...)` (the scattered-cohort path used on real
#' panels like `bacondecomp::divorce`).
#'
#' @param x A fitted `"fetwfe"`, `"fetwfe_etwfe"`, `"betwfe"` or `"twfeCovs"` object.
#' @param G Integer; the number of treated cohorts.
#' @param T Integer; the number of time periods.
#' @return A list with three elements: `cohort_offsets_int` (integer vector of
#'   length `G`), `first_inds` (integer vector of length `G`), and
#'   `cohort_labels`, the fit's cohort labels (`.fit_cohort_labels(x)`) when
#'   the offsets were mapped from them, or `NULL` when the resolver fell back
#'   to the consecutive-cohort offsets.
#' @keywords internal
#' @noRd
.resolve_cohort_offsets_and_first_inds <- function(x, G, T) {
	cohort_offsets_int <- .derive_cohort_offsets_from_fit(x)
	if (is.null(cohort_offsets_int)) {
		list(
			cohort_offsets_int = seq.int(2L, G + 1L),
			first_inds = getFirstInds(G = G, T = T),
			cohort_labels = NULL
		)
	} else {
		list(
			cohort_offsets_int = cohort_offsets_int,
			first_inds = getFirstIndsFromOffsets(
				cohort_offsets_int = cohort_offsets_int,
				T = T
			),
			cohort_labels = .fit_cohort_labels(x)
		)
	}
}

#' True (or estimated) per-event-time treatment effects from cohort-time cells
#'
#' @description The single source of truth for the event-time point-estimate
#'   aggregation `tau_E(e) = sum_{g in V_e} w_g * cell(g, e)`, where `V_e` is the
#'   set of cohorts still observed at event time `e`, `w_g` is cohort `g`'s
#'   probability normalized within `V_e`, and
#'   `cell(g, e) = cell_effects[first_inds[g] + e]`. Called by
#'   `.event_study_core()` (with `empty_value = 0`) and by [getTes()] (truth
#'   side, default `empty_value = NA`); #389. Feeding a DGP's true cells
#'   (`coefs$beta[treat_inds]`) gives the true event-time effects.
#' @param cell_effects Numeric length `num_treats`; per-`(g, t)` effects in
#'   `treat_inds` order.
#' @param first_inds Integer length `G`; index within `cell_effects` of each
#'   cohort's event-time-0 cell.
#' @param cohort_offsets_int Integer length `G`; each cohort's adoption offset,
#'   used to decide which cohorts reach event time `e`.
#' @param cohort_probs Numeric length `G`; cohort probabilities (any positive
#'   scaling; normalized within `V_e`).
#' @param T Integer; number of time periods. Event times run `0:(T - 2)`.
#' @param empty_value Numeric scalar written at an event time no cohort reaches
#'   (`length(V_e) == 0`) or where the within-`V_e` probability mass is
#'   non-positive/non-finite. Defaults to `NA_real_` (the truth convention: the
#'   effect is undefined there); the estimator loops pass `0`.
#' @return Named numeric length `T - 1`; the event-time effects with names
#'   `as.character(0:(T - 2))`, `empty_value` where no cohort reaches that event
#'   time.
#' @keywords internal
#' @noRd
.true_event_time_effects <- function(
	cell_effects,
	first_inds,
	cohort_offsets_int,
	cohort_probs,
	T,
	empty_value = NA_real_
) {
	num_treats <- length(cell_effects)
	event_times <- 0:(T - 2L)
	out <- rep(empty_value, length(event_times))
	for (k in seq_along(event_times)) {
		e <- event_times[k]
		V_e <- which(cohort_offsets_int <= T - e)
		if (length(V_e) == 0L) {
			next
		}
		probs_Ve <- cohort_probs[V_e]
		S_V <- sum(probs_Ve)
		if (!is.finite(S_V) || S_V <= 0) {
			next
		}
		weights_Ve <- probs_Ve / S_V
		psi <- numeric(num_treats)
		for (j in seq_along(V_e)) {
			psi[first_inds[V_e[j]] + e] <- weights_Ve[j]
		}
		out[k] <- as.numeric(crossprod(psi, cell_effects))
	}
	names(out) <- as.character(event_times)
	out
}

#' Event times some cohort reaches
#'
#' @description Internal helper (#515): the event times `e` in `0:(T - 2)` whose
#'   valid cohort set `V_e`, the cohorts with `cohort_offsets_int <= T - e`, is
#'   not empty.
#' @inheritParams .true_event_time_effects
#' @return Integer vector of those event times, in increasing order.
#' @keywords internal
#' @noRd
.reached_event_times <- function(cohort_offsets_int, T) {
	event_times <- 0:(T - 2L)
	event_times[vapply(
		event_times,
		function(e) any(cohort_offsets_int <= T - e),
		logical(1L)
	)]
}

#' Core event-study aggregation across `fetwfe`, `etwfe`, and `betwfe`
#'
#' @description Computes pooled event-time treatment effects, standard errors
#'   (`var_1(e)` and `var_2(e)` via `.resolve_selected_support()` and
#'   `.event_study_var2()`), and pointwise or simultaneous confidence bounds
#'   for fitted `"fetwfe"`, `"fetwfe_etwfe"`, and `"betwfe"` objects.
#' @inheritParams eventStudy
#' @return An `"eventStudy"` data frame assembled by `.finish_event_study()`.
#' @keywords internal
#' @noRd
.event_study_core <- function(x, alpha = NULL, ci_type = NULL) {
	# Method-entry precondition (#86, #73): validates the fitted object and
	# derives `has_valid_ses`.
	contract <- .check_for_event_study(x)

	if (is.null(alpha)) {
		alpha <- x$alpha
	}
	.validate_alpha_arg(alpha, "eventStudy")
	z <- stats::qnorm(1 - alpha / 2)
	ci_type <- .resolve_event_study_ci_type(x, ci_type)

	is_fetwfe <- inherits(x, "fetwfe")
	if (is_fetwfe) {
		if (is.null(x$internal) || is.null(x$internal$theta_hat)) {
			stop(
				"eventStudy(): theta_hat missing from x$internal. Re-fit with fetwfe() at version 1.7.0 or later.",
				call. = FALSE
			)
		}
	} else if (is.null(x$cohort_probs_overall)) {
		stop(
			"eventStudy(): cohort_probs_overall missing from object. Re-fit with etwfe() / betwfe() at version 1.7.0 or later.",
			call. = FALSE
		)
	}

	beta_hat <- x$beta_hat
	treat_inds <- x$treat_inds
	num_treats <- length(treat_inds)
	N <- x$N
	T <- x$T
	G <- x$G
	sig_eps_sq <- x$sig_eps_sq
	cohort_probs_overall <- x$cohort_probs_overall
	X_final <- if (is_fetwfe) x$internal$X_final else x$X_final
	y_final <- if (is_fetwfe) x$internal$y_final else x$y_final
	se_type <- if (is.null(x$se_type)) "default" else x$se_type
	is_indep <- isTRUE(x$indep_counts_used)

	offs <- .resolve_cohort_offsets_and_first_inds(x, G = G, T = T)
	cohort_offsets_int <- offs$cohort_offsets_int
	first_inds <- offs$first_inds
	tes <- beta_hat[treat_inds]

	# Selected support + treatment-block map, single-sourced (#400).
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
	theta_hat_treat_sel <- sup$theta_sel
	d_inv_treat_sel <- sup$d_inv_treat_sel

	# Recompute the Gram inverse (+ cluster sandwich if se_type = "cluster") on
	# the selected support; single-sourced across accessors (#400).
	calc_ses <- contract$has_valid_ses
	gram_inv <- NULL
	sandwich_full <- NULL
	treat_block_mask <- NULL
	if (calc_ses && length(sel_treat_inds_shifted) > 0) {
		gs <- .recompute_gram_and_sandwich(
			X_final = X_final,
			y_final = y_final,
			N = N,
			T = T,
			treat_inds = treat_inds,
			num_treats = num_treats,
			sel_feat_inds = sel_feat_inds,
			sel_treat_inds_shifted = sel_treat_inds_shifted,
			se_type = se_type
		)
		gram_inv <- gs$gram_inv
		calc_ses <- gs$calc_ses
		sandwich_full <- gs$sandwich_full
		treat_block_mask <- gs$treat_block_mask
	} else {
		calc_ses <- FALSE
	}

	event_times <- .reached_event_times(cohort_offsets_int, T)
	estimates <- unname(.true_event_time_effects(
		cell_effects = tes,
		first_inds = first_inds,
		cohort_offsets_int = cohort_offsets_int,
		cohort_probs = cohort_probs_overall,
		T = T,
		empty_value = 0
	))[event_times + 1L]
	ses <- numeric(length(event_times))
	n_cohorts <- integer(length(event_times))

	for (k in seq_along(event_times)) {
		e <- event_times[k]
		V_e <- which(cohort_offsets_int <= T - e)
		n_cohorts[k] <- length(V_e)
		if (length(V_e) == 0L) {
			ses[k] <- NA_real_
			next
		}

		probs_Ve <- cohort_probs_overall[V_e]
		S_V <- sum(probs_Ve)
		if (S_V <= 0) {
			ses[k] <- NA_real_
			next
		}
		weights_Ve <- probs_Ve / S_V

		if (!calc_ses) {
			ses[k] <- NA_real_
			next
		}

		# psi_e_theta on the selected treatment support:
		# psi_e_theta[col] = sum_{g in V_e} weights_Ve[g] * d_inv_treat_sel[idx(g, e), col]
		psi_e_theta <- numeric(length(sel_treat_inds_shifted))
		for (j in seq_along(V_e)) {
			g <- V_e[j]
			psi_e_theta <- psi_e_theta +
				weights_Ve[j] * d_inv_treat_sel[first_inds[g] + e, ]
		}

		# var_1(e): regression-coefficient variance on the selected support.
		if (identical(se_type, "cluster")) {
			psi_full <- numeric(ncol(sandwich_full))
			psi_full[treat_block_mask] <- psi_e_theta
			# Floor and diagnose the PSD cluster-sandwich quadratic form
			# (#84 item 9, #139).
			var_1_e <- .floor_cluster_quad(
				as.numeric(t(psi_full) %*% sandwich_full %*% psi_full),
				"event_study/var_1_e"
			)
		} else {
			var_1_e <- sig_eps_sq *
				as.numeric(
					t(psi_e_theta) %*% gram_inv %*% psi_e_theta
				) /
				(N * T)
		}

		# var_2(e): cohort-probability delta-method variance.
		var_2_e <- .event_study_var2(
			e = e,
			V_e = V_e,
			theta_hat_treat_sel = theta_hat_treat_sel,
			d_inv_treat_sel = d_inv_treat_sel,
			cohort_probs_overall = cohort_probs_overall,
			first_inds = first_inds,
			N = N,
			T = T,
			G = G
		)

		# Combine var_1(e) and var_2(e) (Theorem 6.4(c') / (c)).
		ses[k] <- sqrt(.combine_att_variance(
			var_1_e,
			var_2_e,
			is_indep,
			se_type
		))
	}

	.finish_event_study(
		x,
		alpha,
		ci_type,
		calc_ses,
		event_times,
		n_cohorts,
		estimates,
		ses,
		z
	)
}

#' Per-event-time second-variance term for event-study aggregation
#'
#' @description Computes the cohort-probability delta-method variance
#'   `var_2(e)` at event time `e` across `"fetwfe"`, `"fetwfe_etwfe"`, and
#'   `"betwfe"` fits using the unified `.resolve_selected_support()`
#'   representation. Parallel to `getSecondVarTermDataApp()` with the
#'   cohort-block time-averaging Jacobian replaced by a single-row selection at
#'   `first_inds[g] + e` and `cohort_probs_overall` masked to zero outside
#'   `V_e` via `.build_jacobian(..., mode = "per_effect_masked")`. When
#'   `|V_e| <= 1` or the masked probability mass is non-positive, returns the
#'   structural zero `0` directly; otherwise floors and diagnoses the quadratic
#'   form through `.floor_cohort_prob_var()` (#474).
#' @inheritParams .build_jacobian
#' @param theta_hat_treat_sel Numeric vector of selected treatment coefficients
#'   from `.resolve_selected_support()` (fused theta-space for `"fetwfe"`,
#'   beta-space `tes[sel_treat_inds_shifted]` for `"fetwfe_etwfe"` and
#'   `"betwfe"`).
#' @param d_inv_treat_sel Numeric matrix (`num_treats` x `p_sel`) from
#'   `.resolve_selected_support()` mapping selected treatment coordinates to
#'   beta-space cells (inverse fusion treatment block for `"fetwfe"`,
#'   selected-column identity matrix for `"fetwfe_etwfe"` and `"betwfe"`).
#' @param N Integer; total number of units.
#' @param T Integer; number of time periods.
#' @return Numeric scalar; the floored `var_2(e)` variance component.
#' @keywords internal
#' @noRd
.event_study_var2 <- function(
	e,
	V_e,
	theta_hat_treat_sel,
	d_inv_treat_sel,
	cohort_probs_overall,
	first_inds,
	N,
	T,
	G
) {
	# Masked cohort_probs_overall: zero outside V_e
	masked <- numeric(G)
	masked[V_e] <- cohort_probs_overall[V_e]
	S_V <- sum(masked)
	if (S_V <= 0 || length(V_e) <= 1L) {
		# |V_e| = 1: single-cohort weight is 1; Jacobian rows vanish.
		return(0)
	}

	# Multinomial Sigma_pi_hat on the masked cohort probabilities.
	Sigma_pi_hat <- .multinomial_cov(masked)

	# Per-event-time Jacobian. Consolidated into `.build_jacobian()` (#192).
	jacobian_e <- .build_jacobian(
		cohort_probs_overall = cohort_probs_overall,
		G = G,
		d_inv_treat_sel = d_inv_treat_sel,
		mode = "per_effect_masked",
		V_e = V_e,
		first_inds = first_inds,
		e = e
	)

	# Floor and diagnose the cohort-probability quadratic form (#474).
	# `remedy = NULL`: not on the simultaneous-band path.
	.floor_cohort_prob_var(
		T *
			as.numeric(
				t(theta_hat_treat_sel) %*%
					t(jacobian_e) %*%
					Sigma_pi_hat %*%
					jacobian_e %*%
					theta_hat_treat_sel
			) /
			(N * T),
		"event_study_var2/var_2_e",
		remedy = NULL
	)
}

#' Assemble the event-study output data frame
#'
#' @description Builds the `eventStudy`-classed data frame. By default the
#'   confidence-interval bounds are the pointwise Wald bounds
#'   `estimate +/- z * se`. When `ci_low` / `ci_high` are supplied (the
#'   `ci_type = "simultaneous"` path, #197), those override the pointwise
#'   computation --- the single-function-with-optional-args form keeps the two
#'   bound-construction paths in ONE place (WORKFLOW_LESSONS section 14, avoiding a
#'   sibling `_with_bounds()` copy). `se` is always the same pointwise quantity;
#'   `p_value` defaults to the pointwise Wald p but is overridden when the
#'   `p_value` argument is supplied --- the `ci_type = "simultaneous"`
#'   multiplicity-adjusted dual (#200).
#' @param event_times,n_cohorts,estimates,ses,z See the per-event-time loops.
#' @param ci_low,ci_high Optional numeric vectors (length `length(estimates)`)
#'   to use as the CI bounds instead of `estimate +/- z * se`. `NULL` (default)
#'   computes the pointwise bounds.
#' @param p_value Optional numeric vector (length `length(estimates)`) of
#'   adjusted p-values to use instead of the pointwise Wald p (the
#'   `ci_type = "simultaneous"` path). `NULL` (default) computes the pointwise
#'   Wald p-value.
#' @param band_applied Logical scalar recording whether the returned frame's
#'   `ci_low` / `ci_high` ARE the event-study-family simultaneous band (#460).
#'   Stored on the result as `attr(out, "band_applied")` and read by consumers
#'   as `attr(es, "band_applied")`; it is what labels the event-study preview
#'   header in `print()` / `summary()`. **Required, not defaulted**, and
#'   appended last so the existing positional call is unaffected: this helper
#'   has exactly one production caller and that caller knows the answer exactly,
#'   whereas a default's quiet direction is "label every frame pointwise" --
#'   which is the direction that would make #460 look fixed while it was not.
#' @keywords internal
#' @noRd
.assemble_event_study_df <- function(
	event_times,
	n_cohorts,
	estimates,
	ses,
	z,
	ci_low = NULL,
	ci_high = NULL,
	p_value = NULL,
	band_applied
) {
	if (is.null(ci_low)) {
		ci_low <- estimates - z * ses
	}
	if (is.null(ci_high)) {
		ci_high <- estimates + z * ses
	}
	if (is.null(p_value)) {
		p_value <- .compute_p_values(estimates, ses)
	}
	out <- data.frame(
		event_time = as.integer(event_times),
		n_cohorts = as.integer(n_cohorts),
		estimate = estimates,
		se = ses,
		ci_low = ci_low,
		ci_high = ci_high,
		p_value = p_value
	)
	class(out) <- c("eventStudy", "data.frame")
	attr(out, "band_applied") <- isTRUE(band_applied)
	out
}

#' Finish an event-study aggregation: attach the simultaneous band + assemble
#'
#' @description Tail of `.event_study_core()` (#401 item 1). When
#'   `ci_type == "simultaneous"` and SEs are available (`calc_ses` -- the LOCAL
#'   value, FALSE if the selected-support Gram was singular), overrides the
#'   pointwise bounds with the event-study-family simultaneous band (degrading
#'   to pointwise on any error); then builds the event-study data frame via
#'   `.assemble_event_study_df()`.
#' @param x A fully-classed `fetwfe`/`fetwfe_etwfe`/`betwfe` object.
#' @param alpha Numeric significance level.
#' @param ci_type `"simultaneous"` or `"pointwise"`.
#' @param calc_ses Logical; the LOCAL SE-availability gate.
#' @param event_times,n_cohorts,estimates,ses,z Assembled by the worker loop and
#'   forwarded to `.assemble_event_study_df()`.
#' @return The event-study data frame from `.assemble_event_study_df()`,
#'   carrying `attr(., "band_applied")` (#460).
#' @keywords internal
#' @noRd
.finish_event_study <- function(
	x,
	alpha,
	ci_type,
	calc_ses,
	event_times,
	n_cohorts,
	estimates,
	ses,
	z
) {
	sb <- if (identical(ci_type, "simultaneous") && calc_ses) {
		.event_study_simultaneous_bounds(x, alpha, estimates, ses)
	} else {
		NULL
	}
	.assemble_event_study_df(
		event_times,
		n_cohorts,
		estimates,
		ses,
		z,
		ci_low = sb$ci_low,
		ci_high = sb$ci_high,
		p_value = sb$adjusted_p_values,
		# #460: this is the one site that knows, and it knows exactly. `sb` is
		# NULL both when the gate above refused to ask (`ci_type` is pointwise,
		# or the LOCAL `calc_ses` is FALSE) and when the band helper degraded;
		# `!is.null(sb)` is downstream of both routes. Do NOT re-derive this
		# inside the assembler from `is.null(ci_low)` -- that is an inference
		# where a fact is available.
		band_applied = !is.null(sb)
	)
}

#' Compute event-study-family simultaneous CI bounds at fit time
#'
#' @description Internal helper for the `ci_type = "simultaneous"` default
#'   (#197). Calls the #192 event-study-family worker
#'   `.simultaneous_cis_impl(family = "event_study")` and returns its
#'   `simultaneous_ci_low` / `simultaneous_ci_high`, aligned by position to the
#'   event times `eventStudy()` reports.
#'   Returns `NULL` to fall back to pointwise on any error or shape mismatch.
#'   `suppressMessages()` silences the `se_type = "conservative"`
#'   Bonferroni-substitution `message()` (same verbose-gating rationale as the
#'   cohort helper).
#'
#'   Wherever `ses` is not finite, the simultaneous bounds and adjusted p-values
#'   are forced back to `NA`.
#' @param x A fully-classed `fetwfe`/`fetwfe_etwfe`/`betwfe` object.
#' @param alpha Numeric significance level.
#' @param estimates,ses The per-event-time point estimates and SEs the
#'   `eventStudy()` loop already computed (used for the `NA`-preservation mask).
#' @return A list with `ci_low` / `ci_high` / `adjusted_p_values` (length
#'   `length(estimates)`), or `NULL` to fall back to pointwise. Under
#'   `ci_type = "simultaneous"` the adjusted p-values are the
#'   multiplicity-adjusted duals of the band (#200).
#' @keywords internal
#' @noRd
.event_study_simultaneous_bounds <- function(x, alpha, estimates, ses) {
	# `.fit_band_for_family()` degrades to NULL on error and asserts the row
	# count (`length(estimates)`) defensively. It keeps the #304 degenerate
	# notice a message() here, but this call site deliberately opts IN to the
	# #433 post-selection-fallback warning: a direct `eventStudy()` call hands
	# the user an under-covering `p >= NT` band programmatically, which is the
	# reader that warning exists for. The three renderers that reach
	# `eventStudy()` internally muffle the resulting classed condition at their
	# own call sites (`.event_study_quiet()`, above), so the fit-time precompute
	# and every render stay quiet while this route is loud.
	band <- .fit_band_for_family(
		x,
		"event_study",
		alpha,
		length(estimates),
		warn_highdim_postselection = TRUE,
		# The message names the door the user actually called. The shared text
		# defaults to `simultaneousCIs()`, which on the non-fetwfe branch --
		# whose remedy is "use a fetwfe() fit" -- would name a function the
		# caller neither used nor is being sent to.
		warn_caller = "eventStudy()"
	)
	if (is.null(band)) {
		return(NULL)
	}
	ci_low <- band$ci_low
	ci_high <- band$ci_high
	na_rows <- !is.finite(ses)
	ci_low[na_rows] <- NA_real_
	ci_high[na_rows] <- NA_real_
	# Multiplicity-adjusted p-values (#200) -- the dual of the band.
	adjusted_p_values <- band$adjusted_p_values
	adjusted_p_values[na_rows] <- NA_real_
	list(
		ci_low = ci_low,
		ci_high = ci_high,
		adjusted_p_values = adjusted_p_values
	)
}

# `plot.<class>` methods and the rendering helpers were consolidated
# into `R/plot.R` (#29 PR). The event-study-only versions that used to
# live here have been superseded by a richer dispatch that supports
# both `type = "catt"` and `type = "event_study"`.
