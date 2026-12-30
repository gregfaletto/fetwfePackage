#' Per-(cohort, time) average treatment effects
#'
#' @description
#' Extracts the fully disaggregated treatment-effect estimates from a fitted
#' FETWFE / ETWFE / BETWFE object: one row for every `(cohort, time)` cell, with
#' no averaging over cohorts or over event time. This is the finest-grained view
#' of the estimated effects --- the `num_treats` underlying parameters
#' themselves --- complementing [cohortStudy()] (which averages each cohort's
#' cells over time) and [eventStudy()] (which averages over cohorts at each
#' event time).
#'
#' Like [eventStudy()], this accessor is not available for [twfeCovs()] objects:
#' that estimator has a single treatment-effect parameter per cohort (no
#' per-time disaggregation), so its finest granularity is already
#' [cohortStudy()].
#'
#' Standard errors are recomputed at call time from the fit's stored design (the
#' same machinery [eventStudy()] uses; nothing is added to the fitted object).
#' Under `se_type = "default"` or `"conservative"` they are
#' \eqn{\sqrt{\sigma_\varepsilon^2 \, \psi' G^{-1} \psi / (NT) + v_3}}{sqrt(sigma_eps^2 * psi' G^(-1) psi / (N T) + v_3)},
#' where \eqn{v_3} is the variance from the estimated covariate means of the
#' cohorts (0 without covariates; see `att_se` in [fetwfe()]). The standard
#' errors of a cohort with a single unit leave out the error in that cohort's
#' average covariates, so they are too small if its effects vary with the
#' covariates. On a fit made with `se_type = "cluster"` the cluster-robust
#' sandwich replaces the first term, as in [eventStudy()]. Because each cell is a
#' single cohort-time parameter, the cohort-probability sampling variance that
#' contributes to [eventStudy()]'s pooled standard errors is identically zero
#' here.
#'
#' Confidence intervals and p-values are \emph{pointwise} \eqn{1 - \alpha} Wald
#' quantities (`estimate +/- z * se`). For simultaneous (family-wise) bands
#' over the cell family, use
#' `simultaneousCIs(result, family = "all_post_treatment")`.
#'
#' @param result A fitted object from [fetwfe()], [etwfe()], or [betwfe()] (or
#'   their `*WithSimulatedData()` wrapper analogs, which return the same
#'   classes). [twfeCovs()] objects are not supported (see Description).
#' @param alpha Numeric in `(0, 1)`; the pointwise confidence level is
#'   `1 - alpha`. Defaults to the `alpha` stored on the fit.
#'
#' @return A data frame with class `c("cohortTimeATTs", "data.frame")`
#'   containing one row per `(cohort, time)` treatment-effect cell, sorted by
#'   cohort then time, with columns:
#'   \describe{
#'     \item{cohort}{Character; the cohort label (the calendar time at which the
#'       cohort first received treatment), matching [cohortStudy()].}
#'     \item{time}{Numeric; the time value of the cell: the panel's time value
#'       `e` periods after the cohort's adoption, where the event time
#'       `e = 0, 1, ...` counts periods along the sorted time values. Real panels
#'       carry their actual time values. For synthetic `genCoefs()` /
#'       `simulateData()` fixtures (whose panel runs `1, ..., T`) this coincides
#'       with the 1-based panel-time index.}
#'     \item{estimate}{Numeric; the cell's ATT estimate.}
#'     \item{se}{Numeric; the pointwise standard error. `NA` when standard
#'       errors are unavailable --- the fit computed none (`calc_ses` is
#'       `FALSE`), the Gram matrix on the selected support is singular, or the
#'       penalty zeroed the *entire* treatment block (no cells selected, so there
#'       is no support to recompute the Gram from; this matches [eventStudy()]).
#'       Otherwise `0` for a cell zeroed out by the fusion/bridge penalty while
#'       other cells survive (`fetwfe()` / `betwfe()`).}
#'     \item{ci_low, ci_high}{Numeric; the pointwise `1 - alpha` Wald bounds
#'       `estimate -/+ qnorm(1 - alpha/2) * se`. `NA` when `se` is `NA`;
#'       otherwise `(0, 0)` for a zeroed-out cell.}
#'     \item{p_value}{Numeric; the two-sided pointwise Wald p-value
#'       `2 * pnorm(-|estimate / se|)`. `NA` when `se` is `0` or `NA`.}
#'     \item{selected}{(`fetwfe()` / `betwfe()` only.) Logical; `TRUE` when the
#'       bridge penalty left the cell's estimate nonzero. Absent for `etwfe()`,
#'       which does not perform selection.}
#'   }
#'   Use `tidy(cohortTimeATTs(result))` (with the `broom` package loaded) to
#'   reshape to broom convention; see [tidy.cohortTimeATTs()].
#'
#' @details
#' The cell standard error is computed from `psi`, the cell's row of the
#' (selected) treatment-effect design --- for `fetwfe()` the relevant row of the
#' inverse fusion transform \eqn{D^{-1}} in the transformed (theta) coordinate
#' space, for `betwfe()` / `etwfe()` a unit selector in the original (beta)
#' coordinate space restricted to the selected support. It is
#' never gated on the point estimate: a cell whose estimate is exactly zero
#' because the penalty zeroed it out has an all-zero `psi`.
#'
#' @seealso [cohortStudy()] for the per-cohort (time-averaged) accessor;
#'   [eventStudy()] for the per-event-time (cohort-averaged) accessor;
#'   [simultaneousCIs()] for simultaneous (family-wise) bands over the cell
#'   family (`family = "all_post_treatment"`); [tidy.cohortTimeATTs()] for
#'   broom-shape translation.
#' @examples
#' \dontrun{
#'   coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
#'   dat <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   res <- fetwfeWithSimulatedData(dat)
#'   cta <- cohortTimeATTs(res)
#'   cta
#'   # Broom-shape translation:
#'   if (requireNamespace("broom", quietly = TRUE)) {
#'     broom::tidy(cta)
#'   }
#' }
#' @export
cohortTimeATTs <- function(result, alpha = NULL) {
	if (!inherits(result, c("fetwfe", "fetwfe_etwfe", "betwfe"))) {
		if (inherits(result, "twfeCovs")) {
			stop(
				"cohortTimeATTs() is not available for twfeCovs objects: the ",
				"two-way-fixed-effects-with-covariates estimator has a single ",
				"treatment-effect parameter per cohort (no per-time ",
				"disaggregation). Use cohortStudy() for its per-cohort effects.",
				call. = FALSE
			)
		}
		.stop_unsupported_class(
			result,
			"cohortTimeATTs",
			c("fetwfe", "etwfe", "betwfe")
		)
	}

	contract <- .check_for_event_study(result)
	x <- result

	if (is.null(alpha)) {
		alpha <- x$alpha
	}
	.validate_alpha_arg(alpha, "cohortTimeATTs")

	beta_hat <- x$beta_hat
	treat_inds <- x$treat_inds
	num_treats <- length(treat_inds)
	N <- x$N
	T <- x$T
	G <- x$G
	sig_eps_sq <- x$sig_eps_sq
	se_type <- if (is.null(x$se_type)) "default" else x$se_type
	is_indep <- isTRUE(x$indep_counts_used)
	tes <- beta_hat[treat_inds]

	if (is.null(x$catt_df) || is.null(x$catt_df$cohort)) {
		stop(
			"cohortTimeATTs(): the fitted object has no `catt_df$cohort` slot. ",
			"Re-fit with a current version of fetwfe()/etwfe()/betwfe()/twfeCovs().",
			call. = FALSE
		)
	}
	c_names <- as.character(x$catt_df$cohort)
	stopifnot(length(c_names) == G)

	offs <- .resolve_cohort_offsets_and_first_inds(x, G = G, T = T)
	cohort_offsets_int <- offs$cohort_offsets_int
	first_inds <- offs$first_inds
	first_year <- x$internal$first_year
	# Use panel time_values only when offsets came from fit cohort labels
	# (see .resolve_cohort_offsets_and_first_inds() @return).
	time_values <- if (is.null(offs$cohort_labels)) {
		NULL
	} else {
		.fit_time_values(x)
	}

	is_fetwfe <- inherits(x, "fetwfe")
	is_betwfe <- inherits(x, "betwfe")
	do_selected <- is_fetwfe || is_betwfe

	X_final <- x$internal$X_final
	y_final <- x$internal$y_final
	# cohortTimeATTs indexes per cell, so theta_sel is unused.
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
	d_inv_treat_sel <- sup$d_inv_treat_sel

	calc_ses <- contract$has_valid_ses
	gram_inv <- NULL
	mean_if <- NULL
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
		if (calc_ses) {
			mean_if <- .fit_mean_if(x, sel_feat_inds)
		}
		sandwich_full <- gs$sandwich_full
		treat_block_mask <- gs$treat_block_mask
	} else {
		calc_ses <- FALSE
	}

	cohorts <- character(num_treats)
	times <- numeric(num_treats)
	estimates <- numeric(num_treats)
	ses <- numeric(num_treats)
	row <- 0L

	for (g in seq_len(G)) {
		cell_inds <- .cohort_block_inds(g, G, first_inds, num_treats)
		for (m in seq_along(cell_inds)) {
			idx <- cell_inds[m]
			e <- m - 1L
			row <- row + 1L

			cohorts[row] <- c_names[g]
			# Panel time e periods after adoption; fallback branches handle hand-built
			# objects (first_year offset or 1-based period index).
			times[row] <- if (!is.null(time_values)) {
				time_values[cohort_offsets_int[g] + e]
			} else if (is.null(first_year)) {
				cohort_offsets_int[g] + e
			} else {
				first_year + cohort_offsets_int[g] + e - 1
			}
			estimates[row] <- tes[idx]

			if (!calc_ses) {
				ses[row] <- NA_real_
				next
			}

			if (is_fetwfe) {
				psi_cell <- d_inv_treat_sel[idx, ]
			} else {
				psi_full_treat <- numeric(num_treats)
				psi_full_treat[idx] <- 1
				psi_cell <- psi_full_treat[sel_treat_inds_shifted]
			}

			# Singleton cell has var_2 = 0 (no cohort-probability sampling term).
			if (identical(se_type, "cluster")) {
				psi_full <- numeric(ncol(sandwich_full))
				psi_full[treat_block_mask] <- psi_cell
				var_1 <- .floor_cluster_quad(
					as.numeric(t(psi_full) %*% sandwich_full %*% psi_full),
					"cohort_time_atts/var_1"
				)
			} else {
				var_1 <- .floor_variance_diag(
					sig_eps_sq *
						as.numeric(t(psi_cell) %*% gram_inv %*% psi_cell) /
						(N * T),
					"cohort_time_atts/var_1_model"
				)
			}

			ses[row] <- sqrt(.combine_att_variance(
				var_1 + .cohort_mean_var(mean_if, psi_cell),
				0,
				is_indep,
				se_type
			))
		}
	}
	stopifnot(row == num_treats)

	bounds <- .wald_ci_bounds(estimates, ses, alpha)
	out <- data.frame(
		cohort = cohorts,
		time = times,
		estimate = estimates,
		se = ses,
		ci_low = bounds$ci_low,
		ci_high = bounds$ci_high,
		p_value = .compute_p_values(estimates, ses),
		stringsAsFactors = FALSE
	)
	if (do_selected) {
		out$selected <- estimates != 0
	}

	class(out) <- c("cohortTimeATTs", "data.frame")
	out
}
