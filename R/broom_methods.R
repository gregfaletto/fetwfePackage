# broom S3 methods (tidy, glance, augment). Importing the generics from
# `generics` (re-exported by `broom`) with plain @export follows the
# parsnip / estimatr idiom.

#' @importFrom generics tidy glance augment
NULL

.validate_conf_level <- function(conf.level) {
	.assert_scalar_numeric(
		conf.level,
		"conf.level",
		lo = 0,
		hi = 1,
		lo_inclusive = FALSE,
		hi_inclusive = FALSE,
		msg = paste0(
			"`conf.level` must be a single number in (0, 1); got ",
			paste(deparse(conf.level), collapse = "")
		)
	)
	invisible(NULL)
}

# Shared tidy() worker for fitted estimators. Cohort rows pass through
# fit-time catt_df bounds and p-values (which follow ci_type), while
# statistic stays raw Wald (estimate / std.error); conf.level applies
# only to the overall-ATT row.
.tidy_estimator_output <- function(
	x,
	conf.int = TRUE,
	conf.level = 1 - x$alpha,
	include_selected = inherits(x, c("fetwfe", "betwfe"))
) {
	.check_for_tidy(x)
	.assert_scalar_logical(conf.int, "conf.int")
	.validate_conf_level(conf.level)

	att_term <- "ATT"
	att_estimate <- x$att_hat
	att_se <- x$att_se
	att_statistic <- if (!is.na(att_se) && att_se > 0) {
		att_estimate / att_se
	} else {
		NA_real_
	}
	att_pvalue <- x$att_p_value

	catt <- x$catt_df
	# Numeric-first sort key; see .truncate_catt() in R/class_helpers.R.
	catt <- catt[
		order(
			suppressWarnings(as.numeric(catt$cohort)),
			catt$cohort
		),
		,
		drop = FALSE
	]
	cohort_terms <- paste0("Cohort ", catt$cohort)
	cohort_estimates <- catt[["estimate"]]
	cohort_ses <- catt$se
	cohort_statistics <- ifelse(
		!is.na(cohort_ses) & cohort_ses > 0,
		cohort_estimates / cohort_ses,
		NA_real_
	)
	cohort_pvalues <- catt$p_value

	out <- data.frame(
		term = c(att_term, cohort_terms),
		estimate = c(att_estimate, cohort_estimates),
		std.error = c(att_se, cohort_ses),
		statistic = c(att_statistic, cohort_statistics),
		p.value = c(att_pvalue, cohort_pvalues),
		stringsAsFactors = FALSE
	)

	if (conf.int) {
		# Overall ATT uses user's conf.level (unlike print/summary's fit-time alpha).
		att_ci <- .att_wald_ci(att_estimate, att_se, 1 - conf.level)
		att_lo <- att_ci[1]
		att_hi <- att_ci[2]
		cohort_lo <- catt$ci_low
		cohort_hi <- catt$ci_high
		out$conf.low <- c(att_lo, cohort_lo)
		out$conf.high <- c(att_hi, cohort_hi)
	}

	if (include_selected) {
		att_selected <- x$att_selected
		cohort_selected <- if ("selected" %in% names(catt)) {
			catt$selected
		} else {
			rep(NA, nrow(catt))
		}
		out$selected <- c(att_selected, cohort_selected)
	}

	out
}

.glance_fetwfe_betwfe <- function(x) {
	.check_for_glance(x)
	data.frame(
		nobs = x$N * x$T,
		n_units = x$N,
		n_periods = x$T,
		n_cohorts = x$G,
		n_covs = x$d,
		n_features = x$p,
		lambda_star = x$lambda_star,
		lambda_star_model_size = x$lambda_star_model_size,
		lambda_selection = x$lambda_selection,
		cv_folds = x$cv_folds,
		cv_seed = x$cv_seed,
		sig_eps_sq = x$sig_eps_sq,
		sig_eps_c_sq = x$sig_eps_c_sq,
		alpha = x$alpha,
		se_type = x$se_type,
		indep_counts_used = x$indep_counts_used,
		stringsAsFactors = FALSE
	)
}

.glance_etwfe <- function(x) {
	.check_for_glance(x)
	data.frame(
		nobs = x$N * x$T,
		n_units = x$N,
		n_periods = x$T,
		n_cohorts = x$G,
		n_covs = x$d,
		n_features = x$p,
		sig_eps_sq = x$sig_eps_sq,
		sig_eps_c_sq = x$sig_eps_c_sq,
		alpha = x$alpha,
		se_type = x$se_type,
		indep_counts_used = x$indep_counts_used,
		stringsAsFactors = FALSE
	)
}

.augment_estimator_output <- function(x, data, ...) {
	.check_for_augment(x)
	if (missing(data)) {
		stop(
			"augment(): the fitted object does not store the original panel ",
			"data; supply `data = <pdata you originally passed to the ",
			"estimator>`."
		)
	}
	if (!is.data.frame(data)) {
		stop("augment(): `data` must be a data.frame.")
	}
	data <- as.data.frame(data)

	response <- x$response_col_name
	if (is.null(response)) {
		stop(
			"augment(): the fitted object does not carry `response_col_name` ",
			"(expected on objects produced by fetwfe / etwfe / betwfe / ",
			"twfeCovs from package version 1.9.0 and later). This looks ",
			"like a fitted object from an earlier dev build."
		)
	}

	# `covs` is omitted: unused here, and the validator allows NULL (only on
	# hand-built or legacy objects; shipped d = 0 fits store character(0)).
	needed_slots <- c("time_var", "unit_var", "treatment")
	missing_slots <- needed_slots[
		vapply(needed_slots, function(s) is.null(x[[s]]), logical(1))
	]
	if (length(missing_slots) > 0) {
		stop(
			"augment(): the fitted object is missing slots ",
			paste(missing_slots, collapse = ", "),
			" needed to align `data` with the fitted design. This looks ",
			"like a fitted object from an earlier dev build."
		)
	}

	y_mean <- x$y_mean
	if (is.null(y_mean)) {
		stop(
			"augment(): the fitted object does not carry `y_mean`. This ",
			"looks like a fitted object from an earlier dev build."
		)
	}

	unit_var <- x$unit_var
	time_var <- x$time_var
	treatment <- x$treatment

	if (!(response %in% names(data))) {
		stop(
			"augment(): the response column '",
			response,
			"' (from `x$response_col_name`) is not in `data`. Rename or ",
			"restore that column before calling augment()."
		)
	}
	if (!is.numeric(data[[response]]) || !is.null(dim(data[[response]]))) {
		stop("augment(): column '", response, "' must be numeric.")
	}

	if (!(unit_var %in% names(data))) {
		stop(
			"augment(): the unit column '",
			unit_var,
			"' (from `x$unit_var`) is not in `data`."
		)
	}
	if (!is.character(data[[unit_var]]) || !is.null(dim(data[[unit_var]]))) {
		stop(
			"augment(): unit column '",
			unit_var,
			"' must be a character vector (matching fit-time storage type)."
		)
	}
	if (anyNA(data[[unit_var]])) {
		stop(
			"augment(): unit column '",
			unit_var,
			"' must not contain missing values (NA)."
		)
	}

	if (!(time_var %in% names(data))) {
		stop(
			"augment(): the time column '",
			time_var,
			"' (from `x$time_var`) is not in `data`."
		)
	}
	if (!is.integer(data[[time_var]]) || !is.null(dim(data[[time_var]]))) {
		stop(
			"augment(): time column '",
			time_var,
			"' must be an integer vector (matching fit-time storage type)."
		)
	}
	if (anyNA(data[[time_var]])) {
		stop(
			"augment(): time column '",
			time_var,
			"' must not contain missing values (NA)."
		)
	}

	X <- x$internal$X_ints

	if (nrow(data) < nrow(X)) {
		stop(
			"augment(): `data` has ",
			nrow(data),
			" rows, fewer than the ",
			nrow(X),
			" rows in the fitted design."
		)
	}

	# Repeat the fit-time trimming unless `data` is already pre-trimmed.
	if (nrow(data) != nrow(X)) {
		if (!(treatment %in% names(data))) {
			stop(
				"augment(): the treatment column '",
				treatment,
				"' (from `x$treatment`) is not in `data`, and is required to ",
				"drop the periods and the first-period-treated units that the ",
				"fit dropped when `nrow(data)` exceeds the fitted design."
			)
		}
		if (
			!is.integer(data[[treatment]]) || !is.null(dim(data[[treatment]]))
		) {
			stop(
				"augment(): treatment column '",
				treatment,
				"' must be an integer vector with 0/1 values."
			)
		}
		if (!all(data[[treatment]] %in% c(0L, 1L))) {
			stop(
				"augment(): treatment column '",
				treatment,
				"' must contain only 0L and 1L values (no NAs or other values)."
			)
		}

		# As at fit time, this comes before idCohorts() and leaves a panel
		# with never-treated units unchanged.
		data <- .truncate_if_no_never_treated(
			data,
			time_var = time_var,
			unit_var = unit_var,
			treat_var = treatment
		)

		ret <- idCohorts(
			df = data,
			time_var = time_var,
			unit_var = unit_var,
			treat_var = treatment
		)
		# idCohorts() drops treat_var, so filter original `data` by surviving
		# units to keep all user columns. Relies on idCohorts() making only
		# unit-level drops (partial-time drops would trip the nrow() check below).
		kept_units <- unique(ret$df[[unit_var]])
		data <- data[
			data[[unit_var]] %in% kept_units,
			,
			drop = FALSE
		]
		if (nrow(data) != nrow(X)) {
			stop(
				"augment(): even after dropping the periods and the ",
				"first-period-treated units that the fit dropped, `data` has ",
				nrow(data),
				" rows but the fitted design has ",
				nrow(X),
				". The panel structure does not match what the estimator was ",
				"fit on."
			)
		}
	}

	# Match the (unit_var, time_var) ascending row order of X_ints
	# (prepXints() / addDummies() in R/design_matrix.R).
	data <- data[
		order(data[[unit_var]], data[[time_var]], decreasing = FALSE),
		,
		drop = FALSE
	]

	u_sorted <- data[[unit_var]]
	t_sorted <- data[[time_var]]
	n_units <- length(unique(u_sorted))
	n_times <- length(unique(t_sorted))
	# Byte-order radix sort on UTF-8 avoids collation and encoding ties hiding duplicates.
	u_utf8 <- enc2utf8(u_sorted)
	ord_chk <- order(u_utf8, t_sorted, method = "radix")
	u_chk <- u_utf8[ord_chk]
	t_chk <- t_sorted[ord_chk]
	has_dup_key <- nrow(data) > 1L &&
		any(
			u_chk[-1L] == u_chk[-nrow(data)] &
				t_chk[-1L] == t_chk[-nrow(data)]
		)
	if (n_units != x$N || n_times != x$T || has_dup_key) {
		stop(
			"augment(): `data` must form a balanced ",
			x$N,
			" x ",
			x$T,
			" panel with unique (",
			unit_var,
			", ",
			time_var,
			") rows; observed ",
			n_units,
			" unique units, ",
			n_times,
			" unique time periods",
			if (has_dup_key) {
				paste0(", and duplicate (", unit_var, ", ", time_var, ") rows")
			} else {
				""
			},
			"."
		)
	}

	y_obs <- data[[response]]
	beta <- x$beta_hat

	# Under compound-symmetric GLS whitening (paper eq. g.def / opt.prob),
	# Omega^{-1/2} 1 = c * 1, so subtracting sum(colMeans(X) * beta) gives
	# the zero-mean-residual intercept for both GLS and OLS fits.
	fitted_centered <- as.vector(X %*% beta) - sum(colMeans(X) * beta)
	.fitted <- fitted_centered + y_mean
	.resid <- y_obs - .fitted

	cbind(data, .fitted = .fitted, .resid = .resid)
}

#' Tidy an `fetwfe` fitted object
#'
#' Returns a `broom`-style tidy data frame for an object of class `"fetwfe"`.
#' Row 1 is the overall ATT (`term = "ATT"`); subsequent rows are the
#' cohort-specific ATTs (`term = "Cohort <adoption-time>"`), one per
#' treated cohort, sorted by ascending cohort label. Standard error,
#' z-statistic, and p-value reflect the value of `se_type` used at fit time
#' (model-based by default, cluster-robust under `se_type = "cluster"`).
#' On a fit with standard errors (`calc_ses` is `TRUE`), a cohort that the
#' bridge penalty zeroed out (`selected = FALSE`) carries `0` for `std.error`
#' and `NA` for `statistic` and `p.value`. On a fit without them, every
#' cohort's `std.error` is `NA`.
#'
#' The cohort-row `conf.low` / `conf.high` columns pass through the fit's
#' stored `catt_df` bounds, so they reflect the fit's `ci_type` (#197):
#' simultaneous (family-wise) by default, or pointwise when the fit used
#' `ci_type = "pointwise"`. They are NOT recomputed from `conf.level` (see the
#' `conf.level` note). The overall-ATT row (row 1) is a scalar, so its CI is
#' the pointwise Wald interval at `conf.level` (pointwise == simultaneous for a
#' single effect).
#'
#' @param x An object of class `"fetwfe"` returned by [fetwfe()].
#' @param conf.int Logical. If `TRUE` (default), `conf.low` and `conf.high`
#'   columns are included.
#' @param conf.level Numeric in (0, 1). Applies only to the overall-ATT row
#'   (row 1), whose CI is recomputed at this level; defaults to `1 - x$alpha`
#'   (faithful to the alpha used at fit time; deviates from `broom::tidy.lm`'s
#'   `0.95` default by design). The cohort rows pass through the fit-time
#'   `catt_df` bounds (reflecting the fit's `ci_type` and the fit-time alpha)
#'   and are NOT recomputed at `conf.level` (#197) --- mirroring
#'   [tidy.cohortStudy()]'s stored-bounds behavior.
#' @param ... Unused; present for S3 compatibility.
#' @return A data frame with `G + 1` rows and columns `term`, `estimate`,
#'   `std.error`, `statistic`, `p.value`, optionally `conf.low` /
#'   `conf.high`, and `selected` (logical).
#' @examples
#' \dontrun{
#'   res <- fetwfeWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::tidy(res)
#' }
#' @export
tidy.fetwfe <- function(
	x,
	conf.int = TRUE,
	conf.level = 1 - x$alpha,
	...
) {
	.tidy_estimator_output(x, conf.int, conf.level, include_selected = TRUE)
}

#' Tidy an `etwfe` fitted object
#'
#' Like [tidy.fetwfe()] but for an ETWFE fit. Has no `selected` column
#' (ETWFE does no regularized selection).
#'
#' @param x An object of class `"fetwfe_etwfe"` returned by [etwfe()].
#' @param conf.int Logical; include CI columns.
#' @param conf.level Numeric in (0, 1); defaults to `1 - x$alpha`. Applies only
#'   to the overall-ATT row; the cohort rows pass through the fit-time
#'   `catt_df` bounds (reflecting the fit's `ci_type`) and are not recomputed
#'   at `conf.level` (#197). See [tidy.fetwfe()].
#' @param ... Unused.
#' @return A data frame with `G + 1` rows.
#' @examples
#' \dontrun{
#'   res <- etwfeWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::tidy(res)
#' }
#' @export
tidy.fetwfe_etwfe <- function(
	x,
	conf.int = TRUE,
	conf.level = 1 - x$alpha,
	...
) {
	.tidy_estimator_output(x, conf.int, conf.level, include_selected = FALSE)
}

#' Tidy a `twfeCovs` fitted object
#'
#' Like [tidy.fetwfe_etwfe()] but for a TWFE-with-covariates fit. Has no `selected`
#' column (`twfeCovs` is pure OLS and does no regularized selection).
#' `twfeCovs` estimates one pooled effect per cohort, so the returned frame
#' has the same `G + 1` rows (overall ATT in row 1, then one row per cohort)
#' as the sibling estimators.
#'
#' @param x An object of class `"twfeCovs"` returned by [twfeCovs()].
#' @param conf.int Logical; include CI columns.
#' @param conf.level Numeric in (0, 1); defaults to `1 - x$alpha`. Applies only
#'   to the overall-ATT row; the cohort rows pass through the fit-time
#'   `catt_df` bounds (reflecting the fit's `ci_type`) and are not recomputed
#'   at `conf.level` (#197). See [tidy.fetwfe()].
#' @param ... Unused.
#' @return A data frame with `G + 1` rows.
#' @examples
#' \dontrun{
#'   res <- twfeCovsWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::tidy(res)
#' }
#' @export
tidy.twfeCovs <- function(
	x,
	conf.int = TRUE,
	conf.level = 1 - x$alpha,
	...
) {
	.tidy_estimator_output(x, conf.int, conf.level, include_selected = FALSE)
}

#' Tidy a `betwfe` fitted object
#'
#' Like [tidy.fetwfe()] but for a BETWFE fit. Includes the `selected`
#' column reflecting BETWFE's bridge-penalized selection.
#'
#' @param x An object of class `"betwfe"` returned by [betwfe()].
#' @param conf.int Logical; include CI columns.
#' @param conf.level Numeric in (0, 1); defaults to `1 - x$alpha`. Applies only
#'   to the overall-ATT row; the cohort rows pass through the fit-time
#'   `catt_df` bounds (reflecting the fit's `ci_type`) and are not recomputed
#'   at `conf.level` (#197). See [tidy.fetwfe()].
#' @param ... Unused.
#' @return A data frame with `G + 1` rows.
#' @examples
#' \dontrun{
#'   res <- betwfeWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::tidy(res)
#' }
#' @export
tidy.betwfe <- function(
	x,
	conf.int = TRUE,
	conf.level = 1 - x$alpha,
	...
) {
	.tidy_estimator_output(x, conf.int, conf.level, include_selected = TRUE)
}

# Shared tidy() worker for eventStudy, cohortStudy, and cohortTimeATTs tables.
.tidy_effect_table <- function(
	x,
	caller,
	object_label,
	required,
	term_fn,
	leading_cols = character(0),
	conf.int = TRUE,
	include_selected = FALSE
) {
	read_cols <- c(
		"estimate",
		"se",
		"p_value",
		"ci_low",
		"ci_high",
		leading_cols
	)
	if (!all(read_cols %in% required)) {
		stop(
			".tidy_effect_table(): `required` must cover all read columns; missing: ",
			paste(setdiff(read_cols, required), collapse = ", "),
			call. = FALSE
		)
	}
	.assert_scalar_logical(
		conf.int,
		"conf.int",
		msg = paste0(
			"`conf.int` must be a single non-NA logical (`TRUE` or `FALSE`); got ",
			deparse1(conf.int)
		)
	)
	missing_cols <- setdiff(required, names(x))
	if (length(missing_cols) > 0L) {
		stop(
			caller,
			"(): input is missing required columns: ",
			paste(missing_cols, collapse = ", "),
			". If you have mutated ",
			object_label,
			", restore the original data frame; otherwise please file an issue.",
			call. = FALSE
		)
	}
	estimate <- .subset2(x, "estimate")
	se <- .subset2(x, "se")
	p_value <- .subset2(x, "p_value")
	statistic <- if (length(se) == 0L) {
		numeric(0)
	} else {
		ifelse(!is.na(se) & se > 0, estimate / se, NA_real_)
	}
	term <- term_fn(x)
	cols <- list(term = term)
	for (col in leading_cols) {
		cols[[col]] <- .subset2(x, col)
	}
	cols$estimate <- estimate
	cols$std.error <- se
	cols$statistic <- statistic
	cols$p.value <- p_value
	if (isTRUE(conf.int)) {
		cols$conf.low <- .subset2(x, "ci_low")
		cols$conf.high <- .subset2(x, "ci_high")
	}
	if (isTRUE(include_selected) && ("selected" %in% names(x))) {
		cols$selected <- .subset2(x, "selected")
	}
	as.data.frame(cols, stringsAsFactors = FALSE, optional = TRUE)
}

#' Tidy an `eventStudy` object
#'
#' Returns a `broom`-style tidy data frame for the output of
#' [eventStudy()]. Renames existing columns to broom conventions
#' (`se` -> `std.error`, `p_value` -> `p.value`) and adds a `term`
#' column (`"e<event_time>"`) plus a `statistic` column
#' (`estimate / std.error`) so the schema matches a fit's `tidy()`
#' for downstream `bind_rows()` consumers.
#'
#' The `eventStudy()` output stores its confidence-interval bounds (`ci_low` /
#' `ci_high`), which reflect the `ci_type` used in [eventStudy()] (#197):
#' simultaneous (family-wise, uniform) by default, or pointwise when
#' `ci_type = "pointwise"`. When `conf.int = TRUE` (the default), `conf.low` /
#' `conf.high` PASS THROUGH those stored bounds rather than recomputing from
#' `estimate +/- z * se` --- so the tidied event-study CIs agree with
#' `print` / `summary` / `plot` and with [simultaneousCIs()] under the default.
#' When `conf.int = FALSE`, the CI columns are omitted.
#'
#' @param x An object of class `"eventStudy"` returned by
#'   [eventStudy()].
#' @param conf.int Logical; include `conf.low` / `conf.high` columns.
#' @param conf.level Numeric in (0, 1). Retained for `broom`-convention parity
#'   (default `0.95`) but no longer recomputes the event-study CIs: as of
#'   version 1.16.0 (#197) the `conf.low` / `conf.high` columns pass through the
#'   `eventStudy` object's stored `ci_low` / `ci_high` (reflecting the
#'   `ci_type` used in [eventStudy()]). To change the confidence level, recompute `eventStudy(fit,
#'   alpha = ...)` at the desired alpha first.
#' @param ... Unused.
#' @return A data frame with one row per event-time and columns `term`,
#'   `event_time`, `n_cohorts`, `estimate`, `std.error`, `statistic`,
#'   `p.value`, and (when `conf.int = TRUE`) `conf.low` / `conf.high`.
#' @examples
#' \dontrun{
#'   res <- fetwfeWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::tidy(eventStudy(res))
#' }
#' @export
tidy.eventStudy <- function(
	x,
	conf.int = TRUE,
	conf.level = 0.95,
	...
) {
	.validate_conf_level(conf.level)
	.tidy_effect_table(
		x = x,
		caller = "tidy.eventStudy",
		object_label = "the `eventStudy` object",
		required = c(
			"event_time",
			"n_cohorts",
			"estimate",
			"se",
			"ci_low",
			"ci_high",
			"p_value"
		),
		term_fn = function(df) {
			paste0("e", .subset2(df, "event_time"), recycle0 = TRUE)
		},
		leading_cols = c("event_time", "n_cohorts"),
		conf.int = conf.int,
		include_selected = FALSE
	)
}

#' Tidy a `cohortStudy` object
#'
#' Returns a `broom`-style tidy data frame for the output of
#' [cohortStudy()]. Renames the snake_case columns of `catt_df` to broom
#' conventions (`se` -> `std.error`, `p_value` -> `p.value`, and when
#' `conf.int = TRUE`, `ci_low` / `ci_high` -> `conf.low` / `conf.high`) and
#' adds a `term` column (`"cohort_<cohort label>"`) plus a `statistic` column
#' (`estimate / std.error`) so the schema matches `tidy.eventStudy()`
#' for downstream `bind_rows()` consumers. When the input carries a
#' `selected` column (`fetwfe` / `betwfe`), it is passed through as the
#' final column.
#'
#' Confidence intervals come from the cohort fit's stored bounds (which
#' encode the alpha passed at fit time); like [tidy.eventStudy()], this
#' method does not recompute the CIs at a custom `conf.level` because the
#' standard errors in `catt_df` are already paired with the fit-time
#' bounds (`ci_low` / `ci_high`), so re-emitting those is the
#' minimum-surprise behavior. When `conf.int = FALSE`, `conf.low` and
#' `conf.high` are omitted.
#'
#' @param x A `cohortStudy` object returned by [cohortStudy()].
#' @param conf.int Logical; include `conf.low` / `conf.high` columns (default
#'   `TRUE`).
#' @param ... Unused; present for S3 compatibility.
#' @return A data frame with one row per treated cohort and columns
#'   `term`, `estimate`, `std.error`, `statistic`, `p.value`, (when
#'   `conf.int = TRUE`) `conf.low` / `conf.high`, and (if present in the
#'   input) `selected`.
#' @examples
#' \dontrun{
#'   res <- fetwfeWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::tidy(cohortStudy(res))
#' }
#' @export
tidy.cohortStudy <- function(x, conf.int = TRUE, ...) {
	.tidy_effect_table(
		x = x,
		caller = "tidy.cohortStudy",
		object_label = "the `catt_df` slot",
		required = c(
			"cohort",
			"estimate",
			"se",
			"ci_low",
			"ci_high",
			"p_value"
		),
		term_fn = function(df) {
			paste0("cohort_", .subset2(df, "cohort"), recycle0 = TRUE)
		},
		leading_cols = character(0),
		conf.int = conf.int,
		include_selected = TRUE
	)
}

#' Tidy a `cohortTimeATTs` object
#'
#' Returns a `broom`-style tidy data frame for the output of
#' [cohortTimeATTs()]. Renames the snake_case columns to broom conventions
#' (`se` -> `std.error`, `p_value` -> `p.value`, and when `conf.int = TRUE`,
#' `ci_low` / `ci_high` -> `conf.low` / `conf.high`), keeps the `time`
#' column, and adds a `term` column (`"cohort_<cohort label>_time_<time>"`)
#' plus a `statistic` column (`estimate / std.error`) so the schema
#' parallels [tidy.cohortStudy()] and [tidy.eventStudy()] for downstream
#' `bind_rows()` consumers. When the input carries a `selected` column
#' (`fetwfe` / `betwfe`), it is passed through as the final column.
#'
#' Confidence intervals are the pointwise `1 - alpha` Wald bounds
#' [cohortTimeATTs()] computed (encoding the `alpha` passed there); like
#' [tidy.cohortStudy()] this method passes them through rather than
#' recomputing at a custom `conf.level`. When `conf.int = FALSE`, `conf.low`
#' and `conf.high` are omitted.
#'
#' @param x A `cohortTimeATTs` object returned by [cohortTimeATTs()].
#' @param conf.int Logical; include `conf.low` / `conf.high` columns (default
#'   `TRUE`).
#' @param ... Unused; present for S3 compatibility.
#' @return A data frame with one row per `(cohort, time)` cell and columns
#'   `term`, `time`, `estimate`, `std.error`, `statistic`, `p.value`, (when
#'   `conf.int = TRUE`) `conf.low` / `conf.high`, and (if present in the
#'   input) `selected`.
#' @examples
#' \dontrun{
#'   res <- fetwfeWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::tidy(cohortTimeATTs(res))
#' }
#' @export
tidy.cohortTimeATTs <- function(x, conf.int = TRUE, ...) {
	.tidy_effect_table(
		x = x,
		caller = "tidy.cohortTimeATTs",
		object_label = "the `cohortTimeATTs` object",
		required = c(
			"cohort",
			"time",
			"estimate",
			"se",
			"ci_low",
			"ci_high",
			"p_value"
		),
		term_fn = function(df) {
			paste0(
				"cohort_",
				.subset2(df, "cohort"),
				"_time_",
				.subset2(df, "time"),
				recycle0 = TRUE
			)
		},
		leading_cols = "time",
		conf.int = conf.int,
		include_selected = TRUE
	)
}

#' Tidy a `FETWFE_tes` simulation truth object
#'
#' Returns a `broom`-style tidy data frame for the population-truth
#' object returned by [getTes()]. Row 1 is the overall true ATT
#' (`term = "ATT_true"`); subsequent rows are the true cohort ATTs
#' (`term = "Cohort <adoption-time>"`, using the simulator's
#' convention that cohort `g` adopts at calendar time `g + 1`, so
#' the labels match what `tidy()` uses on a fitted panel
#' generated from the same `FETWFE_coefs`). Standard error /
#' statistic / p-value columns are always `NA_real_` --- there is no
#' sampling distribution for a population truth. When
#' `conf.int = TRUE` (default, matching the sibling tidy methods),
#' `conf.low` / `conf.high` columns are included and also set to
#' `NA_real_`. When `conf.int = FALSE`, those columns are omitted.
#'
#' @param x An object of class `"FETWFE_tes"` returned by [getTes()].
#' @param conf.int Logical; include `conf.low` / `conf.high` columns.
#'   Defaults to `TRUE` to match the sibling tidy methods and preserve
#'   pre-#84 backward compatibility. Population-truth objects have no
#'   sampling distribution, so the CI columns are always filled with
#'   `NA_real_` when included.
#' @param conf.level Numeric in (0, 1). Accepted for broom-convention
#'   parity but unused (no CIs to compute for a population truth);
#'   validated regardless. Defaults to `0.95` (`FETWFE_tes` objects do
#'   not carry an alpha slot, so there is no fitted-object value to
#'   default to).
#' @param ... Unused.
#' @return A data frame with `G + 1` rows and columns `term`,
#'   `estimate`, `std.error`, `statistic`, `p.value`, and (when
#'   `conf.int = TRUE`) `conf.low` / `conf.high`.
#' @examples
#' \dontrun{
#'   coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
#'   broom::tidy(getTes(coefs))
#' }
#' @export
tidy.FETWFE_tes <- function(x, conf.int = TRUE, conf.level = 0.95, ...) {
	.assert_scalar_logical(conf.int, "conf.int")
	.validate_conf_level(conf.level)
	G <- length(x$actual_cohort_tes)
	cohort_times <- .resolve_tes_cohort_times(x)
	terms <- c("ATT_true", paste0("Cohort ", cohort_times))
	estimates <- c(x$att_true, x$actual_cohort_tes)
	out <- data.frame(
		term = terms,
		estimate = estimates,
		std.error = rep(NA_real_, G + 1L),
		statistic = rep(NA_real_, G + 1L),
		p.value = rep(NA_real_, G + 1L),
		stringsAsFactors = FALSE
	)
	if (conf.int) {
		out$conf.low <- rep(NA_real_, G + 1L)
		out$conf.high <- rep(NA_real_, G + 1L)
	}
	out
}

#' Glance an `fetwfe` fitted object
#'
#' Returns a one-row `broom`-style summary data frame with model-level
#' scalars: panel-shape counts (`nobs`, `n_units`, `n_periods`,
#' `n_cohorts`, `n_covs`, `n_features`), bridge-regression tuning
#' (`lambda_star`, `lambda_star_model_size`), variance components
#' (`sig_eps_sq`, `sig_eps_c_sq`), and inference settings (`alpha`,
#' `se_type`, `indep_counts_used`).
#'
#' @param x An object of class `"fetwfe"`.
#' @param ... Unused.
#' @return A one-row data frame with 16 columns.
#' @examples
#' \dontrun{
#'   res <- fetwfeWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::glance(res)
#' }
#' @export
glance.fetwfe <- function(x, ...) {
	.glance_fetwfe_betwfe(x)
}

#' Glance an `etwfe` fitted object
#'
#' Like [glance.fetwfe()] but omits the `lambda_star` /
#' `lambda_star_model_size` columns --- ETWFE has no regularization.
#'
#' @param x An object of class `"fetwfe_etwfe"`.
#' @param ... Unused.
#' @return A one-row data frame with 11 columns.
#' @examples
#' \dontrun{
#'   res <- etwfeWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::glance(res)
#' }
#' @export
glance.fetwfe_etwfe <- function(x, ...) {
	.glance_etwfe(x)
}

#' Glance a `twfeCovs` fitted object
#'
#' Like [glance.fetwfe_etwfe()] (and with the same schema): omits the `lambda_star` /
#' `lambda_star_model_size` columns, since `twfeCovs` performs no
#' regularization.
#'
#' @param x An object of class `"twfeCovs"`.
#' @param ... Unused.
#' @return A one-row data frame with 11 columns.
#' @examples
#' \dontrun{
#'   res <- twfeCovsWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::glance(res)
#' }
#' @export
glance.twfeCovs <- function(x, ...) {
	.glance_etwfe(x)
}

#' Glance a `betwfe` fitted object
#'
#' Same schema as [glance.fetwfe()] (BETWFE also has regularization).
#'
#' @param x An object of class `"betwfe"`.
#' @param ... Unused.
#' @return A one-row data frame with 16 columns.
#' @examples
#' \dontrun{
#'   res <- betwfeWithSimulatedData(
#'     simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2),
#'                  N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   )
#'   broom::glance(res)
#' }
#' @export
glance.betwfe <- function(x, ...) {
	.glance_fetwfe_betwfe(x)
}

#' Augment user-supplied data with fitted values and residuals from a fetwfe fit
#'
#' Computes `.fitted = as.vector(X_ints %*% beta_hat) - sum(colMeans(X_ints) * beta_hat) + x$y_mean`
#' and `.resid = data[[x$response_col_name]] - .fitted`, then column-binds those
#' two columns onto the aligned panel. Because each estimator internally centers
#' `y` and fits against column-centered predictors while storing the uncentered
#' design matrix `X_ints`, subtracting `sum(colMeans(X_ints) * beta_hat)` restores
#' the fitted intercept on the original-response scale.
#'
#' `data` is auto-handled to match the fitted design: `data.frame` subclasses
#' (such as a `tibble` / `tbl_df`) are coerced via [as.data.frame()] so a plain
#' `data.frame` is returned, a panel with no never-treated units is truncated as
#' at fit time (periods at or after the latest cohort's start are dropped, with a
#' warning; see `allow_no_never_treated` in [fetwfe()]), any first-period-treated units (whose treatment
#' effect cannot be identified by the estimator) are auto-trimmed via
#' `idCohorts()`, rows are sorted ascending by `(unit, time)`, and the
#' resulting panel is verified to be balanced with `x$N` unique units, `x$T`
#' unique periods, and no duplicate `(unit, time)` rows.
#'
#' @param x An object of class `"fetwfe"`.
#' @param data A panel `data.frame` (or subclass such as a `tibble`, coerced
#'   via [as.data.frame()]) in any row order, containing the numeric response
#'   column (`x$response_col_name`), character `x$unit_var` (no `NA`), integer
#'   `x$time_var` (no `NA`), and --- when `nrow(data)` exceeds the fitted
#'   design so periods or first-period-treated units must be auto-trimmed --- 0/1 integer
#'   `x$treatment`. After any auto-trimming, `data` must form a balanced
#'   `x$N` by `x$T` panel with unique `(unit, time)` rows.
#' @param ... Unused.
#' @return A plain `data.frame` containing the aligned panel (sorted ascending
#'   by `(unit, time)`, auto-trimmed rows dropped) with two extra
#'   numeric columns: `.fitted` and `.resid`.
#' @examples
#' \dontrun{
#'   sim <- simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5,
#'                                eff_size = 2),
#'                       N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   res <- fetwfeWithSimulatedData(sim)
#'   broom::augment(res, data = sim$pdata)
#' }
#' @export
augment.fetwfe <- function(x, data, ...) {
	.augment_estimator_output(x, data, ...)
}

#' Augment user-supplied data with fitted values and residuals from an etwfe fit
#'
#' Same shape as [augment.fetwfe()], dispatched on class `"fetwfe_etwfe"`.
#'
#' @param x An object of class `"fetwfe_etwfe"`.
#' @inheritParams augment.fetwfe
#' @return See [augment.fetwfe()].
#' @examples
#' \dontrun{
#'   sim <- simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5,
#'                                eff_size = 2),
#'                       N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   res <- etwfeWithSimulatedData(sim)
#'   broom::augment(res, data = sim$pdata)
#' }
#' @export
augment.fetwfe_etwfe <- function(x, data, ...) {
	.augment_estimator_output(x, data, ...)
}

#' Augment is not defined for a twfeCovs fit (documented omission)
#'
#' `augment()` is intentionally not provided for `twfeCovs()` objects (#58):
#' the fit's coefficient vector lives in a reduced cohort-level basis that the
#' shared fitted-value path does not match, so a meaningful
#' `.fitted` / `.resid` cannot be reconstructed. Use [tidy.twfeCovs()],
#' [glance.twfeCovs()], or `summary()` instead. Calling this method always
#' raises an error.
#'
#' @param x An object of class `"twfeCovs"`.
#' @param data Ignored.
#' @param ... Ignored.
#' @return (none; raises an error).
#' @export
augment.twfeCovs <- function(x, data, ...) {
	stop(
		"augment() is not defined for twfeCovs(): its coefficient vector is ",
		"in a reduced cohort-level basis that augment()'s fitted-value path ",
		"does not match. Use tidy(), glance(), or summary() instead.",
		call. = FALSE
	)
}

#' Augment user-supplied data with fitted values and residuals from a betwfe fit
#'
#' Same shape as [augment.fetwfe()], dispatched on class `"betwfe"`.
#'
#' @param x An object of class `"betwfe"`.
#' @inheritParams augment.fetwfe
#' @return See [augment.fetwfe()].
#' @examples
#' \dontrun{
#'   sim <- simulateData(genCoefs(G = 3, T = 6, d = 2, density = 0.5,
#'                                eff_size = 2),
#'                       N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   res <- betwfeWithSimulatedData(sim)
#'   broom::augment(res, data = sim$pdata)
#' }
#' @export
augment.betwfe <- function(x, data, ...) {
	.augment_estimator_output(x, data, ...)
}
