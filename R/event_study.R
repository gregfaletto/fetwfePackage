# Event-study aggregation for fetwfe / etwfe / betwfe.

# NSE column names for ggplot2::aes() in .plot_event_study() (R CMD check).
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
#' @description Used by `print()`, `summary()`, and `plot(type = "event_study")`
#'   so rendering does not repeat `fetwfe_highdim_postselection_band` (already
#'   deferred outside `tryCatch()` by `.fit_band_for_family()`).
#'   `withCallingHandlers()` muffles only that class -- beating
#'   `options(warn = 2)` -- while letting the call return normally and letting
#'   all other conditions propagate.
#' @param x A fitted `"fetwfe"`, `"fetwfe_etwfe"`, or `"betwfe"` object.
#' @param ... Forwarded to [eventStudy()].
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

#' Resolve effective `ci_type` for `eventStudy()`
#'
#' @description `NULL` inherits `x$ci_type` (defaulting to `"pointwise"` if
#'   absent on older serialized objects); non-`NULL` is validated via
#'   `match.arg()`.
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
#' Package-wide cohort-offset resolver (`eventStudy()`, `cohortTimeATTs()`,
#' `simultaneousCIs()`, `debiasedATT()`). Falls back to `getFirstInds(G, T)`
#' when `.derive_cohort_offsets_from_fit(x)` returns `NULL`.
#'
#' @param x A fitted `"fetwfe"`, `"fetwfe_etwfe"`, `"betwfe"`, or `"twfeCovs"`
#'   object.
#' @param G,T Integers; treated cohorts and time periods.
#' @return List with `cohort_offsets_int`, `first_inds`, and `cohort_labels`
#'   (`NULL` on consecutive-cohort fallback).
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

#' Per-event-time treatment effects from cohort-time cells
#'
#' @description Aggregates `tau_E(e) = sum_{g in V_e} w_g * cell(g, e)` with
#'   `V_e = {g : cohort_offsets_int[g] <= T - e}` and normalized weights `w_g`.
#'   Shared by `.event_study_core()` (`empty_value = 0`) and [getTes()]
#'   (`empty_value = NA_real_`).
#' @param cell_effects Numeric length `num_treats`; per-`(g, t)` effects in
#'   `treat_inds` order.
#' @param first_inds Integer length `G`; event-time-0 index per cohort.
#' @param cohort_offsets_int Integer length `G`; cohort adoption offsets.
#' @param cohort_probs Numeric length `G`; positive cohort weights.
#' @param T Integer; number of time periods.
#' @param empty_value Numeric scalar for unreached event times or
#'   non-positive/non-finite probability mass.
#' @return Named numeric vector for `0:(T - 2)`.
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
#' @inheritParams eventStudy
#' @return An `"eventStudy"` data frame from `.finish_event_study()`.
#' @keywords internal
#' @noRd
.event_study_core <- function(x, alpha = NULL, ci_type = NULL) {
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
	X_final <- x$internal$X_final
	y_final <- x$internal$y_final
	se_type <- if (is.null(x$se_type)) "default" else x$se_type
	is_indep <- isTRUE(x$indep_counts_used)

	offs <- .resolve_cohort_offsets_and_first_inds(x, G = G, T = T)
	cohort_offsets_int <- offs$cohort_offsets_int
	first_inds <- offs$first_inds
	tes <- beta_hat[treat_inds]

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

		psi_e_theta <- numeric(length(sel_treat_inds_shifted))
		for (j in seq_along(V_e)) {
			g <- V_e[j]
			psi_e_theta <- psi_e_theta +
				weights_Ve[j] * d_inv_treat_sel[first_inds[g] + e, ]
		}

		if (identical(se_type, "cluster")) {
			psi_full <- numeric(ncol(sandwich_full))
			psi_full[treat_block_mask] <- psi_e_theta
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

		# Theorem 6.4(c') / (c).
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

#' Per-event-time cohort-probability variance `var_2(e)`
#'
#' @description Delta-method variance at event time `e` via
#'   `.build_jacobian(..., mode = "per_effect_masked")` and
#'   `.floor_cohort_prob_var()`. Returns `0` when `|V_e| <= 1` or masked mass
#'   is non-positive.
#' @inheritParams .build_jacobian
#' @param theta_hat_treat_sel Selected treatment coefficients from
#'   `.resolve_selected_support()`.
#' @param d_inv_treat_sel Selected treatment transform block (`num_treats` x
#'   `p_sel`) from `.resolve_selected_support()`.
#' @param N,T Integers; total units and time periods.
#' @return Numeric scalar `var_2(e)`.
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
	masked <- numeric(G)
	masked[V_e] <- cohort_probs_overall[V_e]
	S_V <- sum(masked)
	if (S_V <= 0 || length(V_e) <= 1L) {
		# |V_e| = 1: single-cohort weight is 1; Jacobian vanishes.
		return(0)
	}

	Sigma_pi_hat <- .multinomial_cov(masked)

	jacobian_e <- .build_jacobian(
		cohort_probs_overall = cohort_probs_overall,
		G = G,
		d_inv_treat_sel = d_inv_treat_sel,
		mode = "per_effect_masked",
		V_e = V_e,
		first_inds = first_inds,
		e = e
	)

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
#' @description Builds the `"eventStudy"` data frame, defaulting to pointwise
#'   Wald bounds and p-values unless `ci_low`/`ci_high`/`p_value` are supplied.
#' @param event_times,n_cohorts,estimates,ses,z Per-event-time inputs.
#' @param ci_low,ci_high,p_value Optional simultaneous bounds and adjusted
#'   p-values; `NULL` computes pointwise values.
#' @param band_applied Required logical scalar stored as
#'   `attr(out, "band_applied")` (read by `print()` / `summary()`). Left
#'   un-defaulted so callers must pass the fact explicitly, and appended last to
#'   preserve positional calls.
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

#' Attach optional simultaneous band and assemble the event-study data frame
#'
#' @param x A fitted `"fetwfe"`, `"fetwfe_etwfe"`, or `"betwfe"` object.
#' @param alpha Numeric significance level.
#' @param ci_type `"simultaneous"` or `"pointwise"`.
#' @param calc_ses Logical; the LOCAL SE-availability gate.
#' @param event_times,n_cohorts,estimates,ses,z Forwarded to
#'   `.assemble_event_study_df()`.
#' @return An `"eventStudy"` data frame with `attr(., "band_applied")`.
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
		# Pass `!is.null(sb)` directly (do not re-derive from `is.null(ci_low)`
		# inside the assembler): covers both the gate above and degradation.
		band_applied = !is.null(sb)
	)
}

#' Compute event-study-family simultaneous bounds
#'
#' @description Calls `.fit_band_for_family(family = "event_study")`, returning
#'   bounds and adjusted p-values aligned by position to the event times
#'   `eventStudy()` reports (both enumerate via `.reached_event_times()`) and
#'   forced to `NA` wherever `ses` is not finite. Returns `NULL` to fall back
#'   to pointwise on error or row-count mismatch.
#' @param x A fitted `"fetwfe"`, `"fetwfe_etwfe"`, or `"betwfe"` object.
#' @param alpha Numeric significance level.
#' @param estimates,ses Per-event-time estimates and SEs (for `NA` masking).
#' @return List with `ci_low`, `ci_high`, `adjusted_p_values`, or `NULL`.
#' @keywords internal
#' @noRd
.event_study_simultaneous_bounds <- function(x, alpha, estimates, ses) {
	# Opt in to `fetwfe_highdim_postselection_band` so direct `eventStudy()`
	# calls warn (internal renderers muffle via `.event_study_quiet()`).
	band <- .fit_band_for_family(
		x,
		"event_study",
		alpha,
		length(estimates),
		warn_highdim_postselection = TRUE,
		# Prefix the warning with the public door called.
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
	adjusted_p_values <- band$adjusted_p_values
	adjusted_p_values[na_rows] <- NA_real_
	list(
		ci_low = ci_low,
		ci_high = ci_high,
		adjusted_p_values = adjusted_p_values
	)
}
