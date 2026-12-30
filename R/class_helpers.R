#-------------------------------------------------------------------------------
# Shared helpers for S3 class methods
#-------------------------------------------------------------------------------

#' @title Reorder and truncate a CATT data frame for printing
#'
#' @description
#' Reorders `catt_df` by one of five orderings and truncates to the first
#' `max_cohorts` rows. When truncation occurs, attaches the attributes
#' `truncated = TRUE` and `n_discarded = <number dropped>` so the caller can
#' print a "... and N more cohorts" suffix.
#'
#' Every call site passes `max_cohorts` explicitly, so the parameter is
#' positional-required. The per-class option keys are resolved on each
#' `print.<class>()` method's own `max_cohorts =` argument, not here.
#'
#' @param catt_df A data frame with at least the columns `cohort` and
#'   `estimate`, plus `p_value` if `order_by = "pvalue"` is used.
#' @param max_cohorts Integer; maximum number of cohort rows to retain after
#'   sorting. Required positional argument.
#' @param order_by Character; one of `"cohort"`, `"estimate"`, `"abs_estimate"`,
#'   `"pvalue"`, `"none"`. Defaults to `"cohort"`.
#' @return A data frame, possibly truncated, with attributes `truncated`
#'   (logical) and (if truncated) `n_discarded` (integer).
#' @keywords internal
#' @noRd
.truncate_catt <- function(
	catt_df,
	max_cohorts,
	order_by = c("cohort", "estimate", "abs_estimate", "pvalue", "none")
) {
	order_by <- match.arg(order_by)

	idx <- switch(
		order_by,
		# Composite sort key: numeric-cohort-time first, character as
		# tiebreak. The character fallback only matters if some labels
		# aren't numerically coercible (hypothetical -- catt_df$cohort is
		# always as.character(integer time) given the package's
		# `is.integer(time_var)` input validation).
		cohort = order(
			suppressWarnings(as.numeric(catt_df$cohort)),
			catt_df$cohort
		),
		estimate = order(catt_df$estimate),
		abs_estimate = order(abs(catt_df$estimate), decreasing = TRUE),
		pvalue = order(catt_df$p_value),
		none = seq_len(nrow(catt_df))
	)
	catt_df <- catt_df[idx, , drop = FALSE]

	if (nrow(catt_df) > max_cohorts) {
		attr(catt_df, "truncated") <- TRUE
		attr(catt_df, "n_discarded") <- nrow(catt_df) - max_cohorts
		catt_df <- catt_df[seq_len(max_cohorts), , drop = FALSE]
	} else {
		attr(catt_df, "truncated") <- FALSE
	}
	catt_df
}

#' @title Truncate an eventStudy frame to a max number of event times
#'
#' @description
#' Internal helper used by `.print_estimator_output()` and
#' `.summary_estimator_output()` to render a preview of event-study
#' effects matching the existing CATT-preview style. Mirrors
#' `.truncate_catt()` in shape (preserves class via `head()`-style
#' subsetting, sets `truncated` / `n_discarded` attributes), but
#' simpler -- `eventStudy()` already returns rows in `event_time`
#' order so no sort step is needed.
#'
#' @param es An `eventStudy`-classed data frame.
#' @param max_event_times Integer; the maximum number of rows to
#'   preserve. If `nrow(es) > max_event_times`, the head is kept and
#'   the rest discarded; otherwise `es` is returned unchanged.
#' @return A data frame, possibly truncated, with attributes
#'   `truncated` (logical) and (if truncated) `n_discarded` (integer).
#' @keywords internal
#' @noRd
.truncate_event_study <- function(es, max_event_times) {
	if (nrow(es) > max_event_times) {
		attr_truncated <- TRUE
		n_discarded <- nrow(es) - max_event_times
		es <- es[seq_len(max_event_times), , drop = FALSE]
	} else {
		attr_truncated <- FALSE
		n_discarded <- 0L
	}
	attr(es, "truncated") <- attr_truncated
	if (attr_truncated) {
		attr(es, "n_discarded") <- n_discarded
	}
	es
}

#' @title Print a data frame with the package's standard formatting
#'
#' @description
#' Internal one-line helper that wraps `print()` with `row.names = FALSE` and
#' `right = TRUE` to render the preview tables consistently. Returns
#' `invisible()` so it can be chained inside a print-method body without
#' producing a second visible printout.
#'
#' @param df A data frame to print.
#' @return `invisible(NULL)`.
#' @keywords internal
#' @noRd
.print_catt_tbl <- function(df) {
	print(df, row.names = FALSE, right = TRUE)
	invisible()
}

#-------------------------------------------------------------------------------
# Constructor-validator helpers (issue #85).
#
# Shared cross-slot contract assertions used by .validate_fetwfe /
# .validate_etwfe / .validate_betwfe / .validate_twfeCovs. Each helper
# checks one contract family and stops with a structured error message
# on violation. Contract violations are programmer bugs (the estimator
# constructed a malformed object) -- they should never reach a user under
# correct usage. The error message includes (a) which class's validator
# fired, (b) which contract failed, (c) actual vs expected when useful.
#-------------------------------------------------------------------------------

#' @title Stop with a structured error if any expected slot is missing
#' @keywords internal
#' @noRd
.stop_if_missing_slots <- function(x, expected, cls, where = NULL) {
	missing_slots <- setdiff(expected, names(x))
	if (length(missing_slots) > 0) {
		prefix <- if (is.null(where)) "" else paste0(" (in `", where, "`)")
		stop(
			".validate_",
			cls,
			"(): malformed `",
			cls,
			"` object",
			prefix,
			". Missing slot(s): ",
			paste(missing_slots, collapse = ", "),
			". This is a programmer-side contract violation -- please ",
			"report at https://github.com/gregfaletto/fetwfePackage/issues.",
			call. = FALSE
		)
	}
}

#' @title Assert a single contract; stop with a structured message on violation
#' @keywords internal
#' @noRd
.assert_contract <- function(cond, contract_name, cls, detail = "") {
	if (!isTRUE(cond)) {
		stop(
			".validate_",
			cls,
			"(): contract violation `",
			contract_name,
			"`. ",
			detail,
			"\nThis is a programmer-side contract violation -- please ",
			"report at https://github.com/gregfaletto/fetwfePackage/issues.",
			call. = FALSE
		)
	}
}

#' @title C1 -- SE consistency
#' @description
#' When `internal$calc_ses` is FALSE, the estimator cannot produce valid
#' standard errors, so all SE-bearing slots must be NA.
#' @param x A fitted estimator object.
#' @param cls Character scalar naming the estimator class, used in assertion
#'   messages.
#' @return `invisible(NULL)`; stops with a contract violation on failure.
#' @keywords internal
#' @noRd
.check_se_consistency <- function(x, cls) {
	calc_ses <- x[["internal"]][["calc_ses"]]
	if (!isTRUE(calc_ses)) {
		.assert_contract(
			is.na(x$att_se),
			"C1 SE consistency: att_se must be NA when calc_ses is FALSE",
			cls,
			detail = paste0(
				"att_se = ",
				format(x$att_se),
				", internal$calc_ses = ",
				format(calc_ses)
			)
		)
		.assert_contract(
			all(is.na(x$catt_ses)),
			"C1 SE consistency: all catt_ses must be NA when calc_ses is FALSE",
			cls
		)
	}
	invisible(NULL)
}

#' @title C2 -- Selection consistency (fetwfe / betwfe only)
#' @description
#' `att_selected` is TRUE iff at least one cohort's coefficient was selected
#' (i.e., `att_hat != 0`). When the all-zero fallback fires, `att_hat == 0`
#' AND `att_selected == FALSE`.
#' @keywords internal
#' @noRd
.check_selection_consistency <- function(x, cls) {
	.assert_contract(
		isTRUE(x$att_selected) == isTRUE(x$att_hat != 0),
		"C2 selection consistency: att_selected == (att_hat != 0)",
		cls,
		detail = paste0(
			"att_selected = ",
			format(x$att_selected),
			", att_hat = ",
			format(x$att_hat)
		)
	)
}

#' @title C3 -- p-value NA-derivation consistency
#' @keywords internal
#' @noRd
.check_p_value_na <- function(x, cls) {
	se_is_zero_or_na <- is.na(x$att_se) || isTRUE(x$att_se == 0)
	.assert_contract(
		is.na(x$att_p_value) == se_is_zero_or_na,
		"C3 p-value NA: is.na(att_p_value) iff is.na(att_se) || att_se == 0",
		cls,
		detail = paste0(
			"att_se = ",
			format(x$att_se),
			", att_p_value = ",
			format(x$att_p_value)
		)
	)
}

#' @title C4 -- catt_df shape
#' @keywords internal
#' @noRd
.check_catt_df_shape <- function(x, cls) {
	.assert_contract(
		is.data.frame(x$catt_df),
		"C4 catt_df: must be a data.frame",
		cls
	)
	.assert_contract(
		nrow(x$catt_df) == x$G,
		"C4 catt_df: nrow == G",
		cls,
		detail = paste0(
			"nrow(catt_df) = ",
			nrow(x$catt_df),
			", G = ",
			x$G
		)
	)
	.assert_contract(
		"cohort" %in% names(x$catt_df) && is.character(x$catt_df$cohort),
		"C4 catt_df: cohort column present and character",
		cls
	)
	.assert_contract(
		inherits(x$catt_df, "catt_df"),
		"C4 catt_df: object carries the `catt_df` S3 class",
		cls
	)
}

#' @title C10 -- Simultaneous band is never narrower than the pointwise band
#' @description
#' Encodes the invariant that a family-wise (uniform) band is never narrower
#' than the per-effect pointwise Wald band (#197). Gated on
#' `isTRUE(x$catt_band_applied)` (so a missing, zero-length, or `NA` slot skips
#' rather than erroring, and a `ci_type = "simultaneous"` fit whose band came
#' back `NULL` is skipped; on package-built objects `catt_band_applied == TRUE`
#' implies `ci_type == "simultaneous"`), at least two cohorts, and all `se`
#' finite and strictly positive (degenerate / selected-out rows are exempt).
#' @keywords internal
#' @noRd
.check_ci_band_width <- function(x, cls) {
	if (!isTRUE(x$catt_band_applied)) {
		return(invisible(NULL))
	}
	cd <- x$catt_df
	se <- cd$se
	if (
		isTRUE(nrow(cd) >= 2L) &&
			all(is.finite(se)) &&
			all(se > 0)
	) {
		z <- stats::qnorm(1 - x$alpha / 2)
		pw_width <- 2 * z * se
		sim_width <- cd$ci_high - cd$ci_low
		.assert_contract(
			all(sim_width >= pw_width - 1e-6 * pmax(pw_width, 1)),
			"C10 simultaneous band >= pointwise band",
			cls
		)
	}
	invisible(NULL)
}

#' @title C5 -- Cohort-probability structural sanity
#' @keywords internal
#' @noRd
.check_cohort_probs <- function(x, cls) {
	.assert_contract(
		length(x$cohort_probs) == x$G,
		"C5 cohort_probs length == G",
		cls,
		detail = paste0(
			"length(cohort_probs) = ",
			length(x$cohort_probs),
			", G = ",
			x$G
		)
	)
	.assert_contract(
		length(x$cohort_probs_overall) == x$G,
		"C5 cohort_probs_overall length == G",
		cls
	)
	.assert_contract(
		all(x$cohort_probs >= 0 & x$cohort_probs <= 1 + 1e-10),
		"C5 cohort_probs in [0, 1]",
		cls
	)
	.assert_contract(
		all(x$cohort_probs_overall >= 0 & x$cohort_probs_overall <= 1 + 1e-10),
		"C5 cohort_probs_overall in [0, 1]",
		cls
	)
	# Strict < 1 matches `.build_jacobian()` (R/variance_machinery.R).
	.assert_contract(
		sum(x$cohort_probs_overall) < 1,
		"C5 sum(cohort_probs_overall) < 1",
		cls,
		detail = paste0(
			"sum = ",
			format(sum(x$cohort_probs_overall), digits = 10)
		)
	)
}

.DUPLICATED_INTERNAL_SLOTS_OLS <- c(
	"X_ints",
	"y",
	"X_final",
	"y_final",
	"calc_ses"
)

#' @title C6 dimension and C8 `calc_ses` contract checks
#' @description Shared C6 (`beta_hat`, `internal$y`, `internal$X_ints`
#'   dimensions) and C8 (`internal$calc_ses` length-1 logical) contract checks
#'   used by all four estimator validators (#401, #432, #614).
#' @inheritParams .check_se_consistency
#' @return `invisible(NULL)`; stops with a contract violation on failure.
#' @keywords internal
#' @noRd
.check_c6_dims <- function(x, cls) {
	# Exact `[[` indexing prevents partial matching on lists.
	internal <- x[["internal"]]
	.assert_contract(
		length(x[["beta_hat"]]) == x[["p"]],
		"C6 length(beta_hat) == p",
		cls
	)
	.assert_contract(
		length(internal[["y"]]) == x[["N"]] * x[["T"]],
		"C6 length(internal$y) == N * T",
		cls
	)
	.assert_contract(
		nrow(internal[["X_ints"]]) == x[["N"]] * x[["T"]],
		"C6 nrow(internal$X_ints) == N * T",
		cls
	)
	.assert_contract(
		is.logical(internal[["calc_ses"]]) &&
			length(internal[["calc_ses"]]) == 1L,
		"C8 calc_ses is length-1 logical",
		cls
	)
	invisible(NULL)
}

#' @title C11 -- Top-level vs. `$internal` slot parity
#' @description Checks that each duplicated slot named in `slots` is identical
#'   at the top level and under `$internal`, using exact `[[` indexing.
#' @inheritParams .check_se_consistency
#' @param slots Character vector of duplicated slot names to check.
#' @return `invisible(NULL)`; stops with a contract violation on failure.
#' @keywords internal
#' @noRd
.check_internal_slot_parity <- function(x, slots, cls) {
	internal <- x[["internal"]]
	for (slot in slots) {
		.assert_contract(
			identical(x[[slot]], internal[[slot]]),
			paste0("C11 ", slot, " == internal$", slot),
			cls,
			detail = paste0(
				"top-level `",
				slot,
				"` differs from `internal$",
				slot,
				"`."
			)
		)
	}
	invisible(NULL)
}

#' @title C7 -- Lambda ordering and model-size bounds (fetwfe / betwfe only)
#' @description
#' Enforces valid penalty ordering (`0 <= lambda.min <= lambda_star <=
#' lambda.max`, with `lambda.max > 0`) and finite integer-valued `[0, p]` bounds
#' on `lambda.max_model_size`, `lambda_star_model_size`, and
#' `lambda.min_model_size` (reported sizes count selected features and exclude
#' the always-present intercept, #269). Cross-endpoint model-size monotonicity
#' is intentionally not enforced because exact `q = 1` lasso paths allow
#' coefficients to drop out and re-enter as `lambda` varies (#617).
#' @keywords internal
#' @noRd
.check_lambda_monotonicity <- function(x, cls) {
	.assert_contract(
		is.finite(x$lambda.max) && x$lambda.max > 0,
		"C7 lambda.max finite and > 0",
		cls
	)
	.assert_contract(
		is.finite(x$lambda.min) && x$lambda.min >= 0,
		"C7 lambda.min finite and >= 0",
		cls
	)
	.assert_contract(
		x$lambda.max >= x$lambda.min,
		"C7 lambda.max >= lambda.min",
		cls
	)
	.assert_contract(
		x$lambda_star >= x$lambda.min && x$lambda_star <= x$lambda.max,
		"C7 lambda_star in [lambda.min, lambda.max]",
		cls
	)
	for (slot in c(
		"lambda.max_model_size",
		"lambda_star_model_size",
		"lambda.min_model_size"
	)) {
		val <- x[[slot]]
		.assert_contract(
			is.numeric(val) &&
				length(val) == 1L &&
				is.finite(val) &&
				val >= 0 &&
				val <= x$p &&
				val == round(val),
			paste0("C7 ", slot, " integer in [0, p]"),
			cls
		)
	}
}

#' @title C8 -- Type sanity (universal across all 4 classes)
#' @description
#' `has_att_selected` is TRUE for fetwfe/betwfe.
#' @keywords internal
#' @noRd
.check_type_sanity <- function(
	x,
	cls,
	has_att_selected = FALSE
) {
	for (slot in c("N", "T", "G", "p")) {
		val <- x[[slot]]
		.assert_contract(
			is.numeric(val) &&
				length(val) == 1L &&
				val > 0L &&
				val == round(val),
			paste0("C8 ", slot, " is positive integer-valued scalar"),
			cls,
			detail = paste0(slot, " = ", format(val))
		)
	}
	# C8 -- the canonical cohort-count field `G` is dual-populated with the
	# same value as the deprecated `R` alias (#41).
	.assert_contract(
		identical(as.numeric(x$G), as.numeric(x$R)),
		"C8 G equals R (dual-populated cohort count)",
		cls,
		detail = paste0("G = ", format(x$G), ", R = ", format(x$R))
	)
	# d may be 0 (no covariates).
	.assert_contract(
		is.numeric(x$d) && length(x$d) == 1L && x$d >= 0L && x$d == round(x$d),
		"C8 d is non-negative integer-valued scalar",
		cls,
		detail = paste0("d = ", format(x$d))
	)
	for (slot in c("time_var", "unit_var", "treatment", "response_col_name")) {
		val <- x[[slot]]
		.assert_contract(
			is.character(val) && length(val) == 1L,
			paste0("C8 ", slot, " is length-1 character"),
			cls
		)
	}
	# A d == 0 fit from the shipped entry points stores character(0), NOT NULL;
	# NULL is allowed here only for hand-built or legacy objects. (#403)
	.assert_contract(
		is.null(x$covs) || is.character(x$covs),
		"C8 covs is NULL or character",
		cls
	)
	.assert_contract(
		x$se_type %in% c("default", "conservative", "cluster"),
		"C8 se_type in c('default', 'conservative', 'cluster')",
		cls,
		detail = paste0("se_type = ", format(x$se_type))
	)
	# C9 (#197): ci_type slot sanity across all four classes.
	.assert_contract(
		length(x$ci_type) == 1L &&
			x$ci_type %in% c("simultaneous", "pointwise"),
		"C9 ci_type in c('simultaneous', 'pointwise')",
		cls,
		detail = paste0("ci_type = ", format(x$ci_type))
	)
	.assert_contract(
		is.logical(x$indep_counts_used) && length(x$indep_counts_used) == 1L,
		"C8 indep_counts_used is length-1 logical",
		cls
	)
	.assert_contract(
		is.numeric(x$y_mean) && length(x$y_mean) == 1L,
		"C8 y_mean is length-1 numeric",
		cls
	)
	.assert_contract(
		is.numeric(x$treat_inds) && length(x$treat_inds) > 0L,
		"C8 treat_inds is non-empty numeric/integer",
		cls
	)
	# treat_int_inds is NULL when d == 0 or for twfeCovs.
	.assert_contract(
		is.null(x$treat_int_inds) || is.numeric(x$treat_int_inds),
		"C8 treat_int_inds is NULL or numeric/integer",
		cls
	)
	.assert_contract(
		is.numeric(x$alpha) &&
			length(x$alpha) == 1L &&
			x$alpha > 0 &&
			x$alpha < 1,
		"C8 alpha in (0, 1)",
		cls,
		detail = paste0("alpha = ", format(x$alpha))
	)
	if (has_att_selected) {
		.assert_contract(
			is.logical(x$att_selected) && length(x$att_selected) == 1L,
			"C8 att_selected is length-1 logical",
			cls
		)
	}
}

#-------------------------------------------------------------------------------
# Method-entry preconditions (issue #86).
#
# Each downstream method that reads from a fitted estimator object calls
# a .check_for_<method>(x) helper at its top. The helper:
#   (1) Re-runs the constructor validator from #85 (defense-in-depth;
#       the object may have been hand-modified between construction and
#       method call).
#   (2) Returns a small named list of method-relevant invariants the
#       method can use rather than re-deriving them.
#-------------------------------------------------------------------------------

#' @title Universal dispatcher: validate any estimator-class object
#' @description Dispatches via `inherits()` to the class validator.
#' @keywords internal
#' @noRd
.assert_estimator_object <- function(x) {
	if (inherits(x, "fetwfe")) {
		.validate_fetwfe(x)
	} else if (inherits(x, "fetwfe_etwfe")) {
		.validate_etwfe(x)
	} else if (inherits(x, "betwfe")) {
		.validate_betwfe(x)
	} else if (inherits(x, "twfeCovs")) {
		.validate_twfeCovs(x)
	} else {
		stop(
			"Expected a `fetwfe`, `fetwfe_etwfe`, `betwfe`, or `twfeCovs` object; got class(es): ",
			paste(class(x), collapse = ", "),
			call. = FALSE
		)
	}
	invisible(x)
}

#' @title Stop with an accessor's class error
#' @description The error an accessor raises for an object of a class it does
#'   not accept, with the refit sentence for an object of class `"etwfe"`
#'   (#523).
#' @param x The object the accessor received.
#' @param fn The accessor's name, without parentheses.
#' @param constructors The functions whose fits `fn` accepts, without
#'   parentheses.
#' @return Does not return.
#' @keywords internal
#' @noRd
.stop_unsupported_class <- function(x, fn, constructors) {
	ctors <- paste0(constructors, "()")
	n <- length(ctors)
	listed <- if (n == 1L) {
		ctors
	} else if (n == 2L) {
		paste(ctors, collapse = " or ")
	} else {
		paste0(paste(ctors[-n], collapse = ", "), ", or ", ctors[n])
	}
	refit <- if (inherits(x, "etwfe")) {
		paste0(
			" An object of class \"etwfe\" is either a fit from the etwfe ",
			"package or an etwfe() fit saved by an earlier version of fetwfe, ",
			"which must be refit."
		)
	} else {
		""
	}
	stop(
		fn,
		"() requires a fitted object from ",
		listed,
		". Got class: ",
		paste(class(x), collapse = ", "),
		".",
		refit,
		call. = FALSE
	)
}

#' @title Method precondition: eventStudy
#' @description Validates the input and derives `has_valid_ses`.
#' @return list(has_valid_ses = logical).
#' @keywords internal
#' @noRd
.check_for_event_study <- function(x) {
	.assert_estimator_object(x)
	list(has_valid_ses = isTRUE(x$internal$calc_ses))
}

#' @title Method precondition: augment
#' @keywords internal
#' @noRd
.check_for_augment <- function(x) {
	.assert_estimator_object(x)
	invisible(x)
}

#' @title Method precondition: tidy
#' @keywords internal
#' @noRd
.check_for_tidy <- function(x) {
	.assert_estimator_object(x)
	invisible(x)
}

#' @title Method precondition: glance
#' @keywords internal
#' @noRd
.check_for_glance <- function(x) {
	.assert_estimator_object(x)
	invisible(x)
}

#' @title Method precondition: plot
#' @keywords internal
#' @noRd
.check_for_plot <- function(x) {
	.assert_estimator_object(x)
	invisible(x)
}

#' @title Method precondition: simultaneousCIs
#' @description Validates the input + derives `has_valid_ses` (the contract
#' gate). Mirrors `.check_for_event_study(x)`.
#' @return list(has_valid_ses = logical).
#' @keywords internal
#' @noRd
.check_for_simultaneous_cis <- function(x) {
	.assert_estimator_object(x)
	list(has_valid_ses = isTRUE(x$internal$calc_ses))
}

#' @title Method precondition: coef
#' @keywords internal
#' @noRd
.check_for_coef <- function(x) {
	.assert_estimator_object(x)
	invisible(x)
}

#-------------------------------------------------------------------------------
# Consolidated print/summary/print.summary bodies and shared rendering pieces.
# Each per-class method pre-resolves class options (header text, gating flags,
# max_cohorts / order_by) and delegates here.
#
# Callers keep the event-study gate (`print` gates on a live
# `.event_study_quiet(x)` call, `summary` on the cached `x$event_study`); only
# the rendering skeleton is shared. Absorbing the gate would collapse the two
# independent facts asserted by `test-event-study-present-in-print-summary-174.R`.
#-------------------------------------------------------------------------------

#' @title Parenthetical naming the standard-error flavor
#'
#' @description
#' Returns the qualifier the print and summary paths append after the words
#' "Std. Error" / "SE" -- `" (cluster-robust)"`, `" (conservative)"`, or `""`
#' for the default. `"conservative"` also gives `""` when `indep_counts_used`
#' is `TRUE`, because the fit then reports the default standard error (#565).
#' The helper deliberately stops at the qualifier rather than
#' returning a finished label, because **the two callers' literals differ**:
#' `.print_estimator_output()` renders `"  Std. Error (cluster-robust): %.4f\n"`
#' while `.print_summary_estimator_output()` renders `"SE (cluster-robust)"`.
#' One shared finished label could not serve both without changing user-visible
#' output, so each caller composes its own surrounding text.
#'
#' @param se_type Character scalar; the fit's `se_type` slot, one of
#'   `"default"`, `"conservative"`, `"cluster"`.
#' @param indep_counts_used Logical scalar; the fit's `indep_counts_used` slot.
#'   `NULL` is treated as `FALSE`.
#' @return A length-1 character: the parenthetical including its leading space,
#'   or `""` for anything other than `"cluster"`, or `"conservative"` without
#'   `indep_counts`.
#' @keywords internal
#' @noRd
.se_qualifier <- function(se_type, indep_counts_used = FALSE) {
	if (identical(se_type, "cluster")) {
		" (cluster-robust)"
	} else if (
		identical(se_type, "conservative") && !isTRUE(indep_counts_used)
	) {
		" (conservative)"
	} else {
		""
	}
}

#' @title Band-type label for a confidence-interval table header
#'
#' @description
#' Returns `"simultaneous"` or `"pointwise"` for the `[<label> NN% CI]` suffix on
#' the CATT and event-study preview headers (#197, #460).
#'
#' Takes the **scalar applied-signal of the family whose header is being
#' labeled**, never the object and never `ci_type`: the CATT header is labeled
#' from the fit's (or summary's) `catt_band_applied` slot and the event-study
#' header from `attr(<event-study frame>, "band_applied")`. `ci_type` records
#' what the user *asked for*; these record what was *applied*, and the two
#' families fail independently, so a fit can carry `ci_type = "simultaneous"`
#' with neither band applied, or with one applied and not the other (#460).
#'
#' @details
#' `NULL` returns `"pointwise"` -- a conservative fallback: on an older
#' serialized object carrying `ci_type` without `catt_band_applied` whose band
#' applied (reachable on `twfeCovs`, where `print`/`summary` run no validator),
#' this understates coverage rather than overstating it.
#'
#' `.check_ci_band_width()` (contract C10) reads `catt_band_applied` directly
#' rather than gating control flow on this display string.
#'
#' @param band_applied Logical scalar or `NULL`; the applied-signal of the
#'   family whose header is being labeled.
#' @return A length-1 character, `"simultaneous"` or `"pointwise"`.
#' @keywords internal
#' @noRd
.band_label <- function(band_applied) {
	if (isTRUE(band_applied)) {
		"simultaneous"
	} else {
		"pointwise"
	}
}

#' @title Rendered caveat for high-dimensional post-selection intervals
#'
#' @description
#' Returns the two-line notice rendered under the CATT preview by `print()` and
#' `summary()`, and adapted for `plot()` captions by `.highdim_plot_caption()`,
#' whenever `isTRUE(calc_ses)` and `isTRUE(p >= N * T_)`, or `NULL` otherwise
#' (#433, #461, #488).
#'
#' Takes **scalars, never the object**: `summary.<class>` lists carry no
#' top-level `p` / `N` / `T` and do not inherit `"fetwfe"`, so
#' `.summary_estimator_output()` resolves the string while it still holds the
#' fit and `print.summary.<class>` renders it directly.
#'
#' @details
#' - Both `fetwfe` and non-`fetwfe` `p >= NT` fits with computed standard errors
#'   receive the caveat (with estimator-specific remedies from
#'   `.highdim_band_remedy()`), regardless of `ci_type`.
#' - `isTRUE(calc_ses)` is load-bearing: a `p >= NT` `fetwfe(gls = FALSE)` fit
#'   can carry `ci_type = "simultaneous"` with all-`NA` `catt_df` bounds.
#'   `band_applied` cannot be inferred from band width because
#'   `sum(nondeg) <= 1` in `.simultaneous_cis_analytic_gaussian()` gives a
#'   simultaneous width equal to the pointwise width at any `K`.
#' - Degenerate (`p >= NT`, all-zero-support) fits still render the notice
#'   unlike the warning: at fit time `#304` is a `message()` suppressed by
#'   `.fit_band_for_family()`, so without this notice an interactive user would
#'   see all-zero bounds under a `[simultaneous 95% CI]` header with no caveat.
#' - For `print()` / `summary()` callers, no method-entry precondition runs
#'   before these reads (`plot()` runs `.check_for_plot(x)`), so each guard is
#'   its own `if`, wrapping the numeric comparison in `isTRUE()`, and
#'   `is.numeric()` prevents lexicographic comparisons like `"356" >= 60 * 5`.
#'
#' @param p,N,T_ Numeric scalars; the design's column count, unit count, and
#'   time-period count. `T_` is spelled with the underscore because `T` is
#'   `TRUE`'s alias.
#' @param calc_ses Logical scalar; whether the fit computed analytic standard
#'   errors.
#' @param is_fetwfe Logical scalar; `inherits(x, "fetwfe")` **on the fit**, not
#'   on a summary object (a `summary.fetwfe` does not inherit `fetwfe`).
#' @param band_applied Logical scalar (default `FALSE`); whether the displayed
#'   family uses the simultaneous fallback band (`TRUE`, selecting `"this band
#'   is the post-selection fallback"`) or pointwise post-selection intervals
#'   (`FALSE`, selecting `"these are post-selection intervals"`).
#' @return A length-1 character ready to `cat()` -- two lines plus a trailing
#'   blank line -- or `NULL` when no notice applies.
#' @keywords internal
#' @noRd
.highdim_postselection_band_notice <- function(
	p,
	N,
	T_,
	calc_ses,
	is_fetwfe,
	band_applied = FALSE
) {
	if (!isTRUE(calc_ses)) {
		return(NULL)
	}
	if (!(is.numeric(p) && is.numeric(N) && is.numeric(T_))) {
		return(NULL)
	}
	if (!isTRUE(p >= N * T_)) {
		return(NULL)
	}
	first_line <- if (isTRUE(band_applied)) {
		paste0(
			"Note: p >= N*T and this band is the post-selection fallback, ",
			"which under-covers.\n"
		)
	} else {
		paste0(
			"Note: p >= N*T and these are post-selection intervals, which ",
			"under-cover.\n"
		)
	}
	paste0(
		first_line,
		"  ",
		.highdim_band_remedy(is_fetwfe),
		"\n\n"
	)
}

#' @title The high-dimensional post-selection caveat, resolved from a fit
#' @description Extracts the scalars `.highdim_postselection_band_notice()`
#'   needs from a fitted estimator object and returns its result (shared by
#'   `.print_estimator_output()`, `.summary_estimator_output()`, and
#'   `.highdim_plot_caption()`).
#' @details Reads `calc_ses` from `x$internal$calc_ses` uniformly across all
#'   four estimator classes.
#' @param x A fitted `fetwfe` / `fetwfe_etwfe` / `betwfe` / `twfeCovs` object (never a
#'   `summary.*` list, which carries no top-level `p` / `N` / `T`).
#' @inheritParams .highdim_postselection_band_notice
#' @return A length-1 character ready to `cat()`, or `NULL` when no notice
#'   applies.
#' @keywords internal
#' @noRd
.highdim_notice_from_fit <- function(
	x,
	band_applied = isTRUE(x$catt_band_applied)
) {
	is_fetwfe <- inherits(x, "fetwfe")
	.highdim_postselection_band_notice(
		p = x$p,
		N = x$N,
		T_ = x$T,
		calc_ses = x$internal$calc_ses,
		is_fetwfe = is_fetwfe,
		band_applied = band_applied
	)
}

#' @title Cohort-mean variance caveat resolved from a fit
#' @description Returns either the earlier-version refit notice (when
#'   `internal$variance_components$att_var_3` is absent on a fit with nonzero
#'   estimated treatment-covariate interactions and positive cohort SEs) or the
#'   one-unit cohort caveat (see `.cohort_mean_if()`). Returns `NULL` when
#'   standard errors were not computed or neither notice applies.
#'   `print()` and `summary()` show it under the CATT preview.
#' @param x A fitted estimator object (never a `summary.*` list).
#' @return A length-1 character ready to `cat()`, or `NULL` when no notice
#'   applies.
#' @keywords internal
#' @noRd
.single_unit_notice_from_fit <- function(x) {
	if (
		!isTRUE(x$internal$calc_ses) ||
			length(x$treat_int_inds) == 0L ||
			!is.matrix(x$internal$X_ints) ||
			!(is.numeric(x$G) && is.numeric(x$T)) ||
			!is.numeric(x$beta_hat)
	) {
		return(NULL)
	}
	if (
		is.null(x$internal$variance_components$att_var_3) &&
			any(x$beta_hat[x$treat_int_inds] != 0) &&
			any(x$catt_df$se > 0, na.rm = TRUE)
	) {
		return(paste0(
			"Note: an earlier version of fetwfe made this fit. Its overall and cohort\n",
			"  standard errors leave out the error in the cohorts' average covariates.\n",
			"  Refit to update them.\n\n"
		))
	}
	single <- x$catt_df$cohort[which(
		colSums(x$internal$X_ints[, seq_len(x$G), drop = FALSE]) == x$T &
			x$catt_df$se > 0
	)]
	if (length(single) == 0L) {
		return(NULL)
	}
	text <- paste0(
		"Note: only one unit in cohort(s) ",
		paste(single, collapse = ", "),
		". Their standard errors (and any overall or event-study standard ",
		"errors that include them) leave out the error in those cohorts' ",
		"average covariates and can be too small."
	)
	paste0(
		paste(strwrap(text, width = 80, exdent = 2), collapse = "\n"),
		"\n\n"
	)
}

#' @title High-dimensional post-selection caveat formatted for a plot caption
#' @description Adapts `.highdim_notice_from_fit()` for `ggplot2::labs()` by
#'   stripping continuation-line indentation and trailing newlines (#461).
#' @inheritParams .highdim_notice_from_fit
#' @return A length-1 two-line character string with no trailing newline, or
#'   `NULL` when no caveat applies.
#' @keywords internal
#' @noRd
.highdim_plot_caption <- function(x, band_applied) {
	notice <- .highdim_notice_from_fit(x, band_applied = band_applied)
	if (is.null(notice)) {
		return(NULL)
	}
	sub("\n+$", "", gsub("\n  ", "\n", notice, fixed = TRUE))
}

#' @title Two-sided Wald interval for a scalar estimate
#'
#' @description
#' Delegates to `.wald_ci_bounds()` and returns an unnamed length-2 numeric,
#' lower bound first. Value-returning rather than `cat()`-emitting because
#' `.tidy_estimator_output()` in `R/broom_methods.R` and `debiasedATT()` in
#' `R/debiased_att.R` consume the bounds programmatically.
#'
#' @details
#' - Print/summary callers pass fit-time `x$alpha` and call no method-entry
#'   precondition; `.tidy_estimator_output()` calls `.check_for_tidy()` and
#'   passes `1 - conf.level`; `debiasedATT()` passes its `alpha` argument.
#' - `unname()` strips names from `x$att["estimate"]` / `x$att["se"]` at the
#'   summary site so the return is always unnamed.
#'
#' @param estimate Numeric scalar; the point estimate.
#' @param se Numeric scalar; its standard error. May be `NA`.
#' @inheritParams .wald_ci_bounds
#' @return An unnamed numeric of length 2: `c(lower, upper)`.
#' @keywords internal
#' @noRd
.att_wald_ci <- function(estimate, se, alpha) {
	b <- .wald_ci_bounds(estimate, se, alpha)
	unname(c(b$ci_low, b$ci_high))
}

#' @title Render one preview block: header, table, truncation footer, blank line
#'
#' @description
#' Shared rendering skeleton for CATT and event-study previews in
#' `.print_estimator_output()` and `.print_summary_estimator_output()`,
#' single-sourcing the `truncated` / `n_discarded` attribute protocol from
#' `.truncate_catt()` / `.truncate_event_study()`.
#'
#' @details
#' `more_fmt` has four values across print/summary and CATT/event study:
#'
#' \preformatted{
#'   print   / CATT         "  ... and %d more cohorts.\n"
#'   print   / event study  "  ... and %d more event times.\n"
#'   summary / CATT         "  ... + %d more cohorts.\n"
#'   summary / event study  "  ... + %d more event times.\n"
#' }
#'
#' The `n_discarded` guard prevents `sprintf("%d", NULL)` -> `character(0)`
#' from silently dropping the footer (reachable if `summary(object,
#' full_catt = TRUE)` passes an un-truncated `catt_df` with a hand-set
#' `truncated = TRUE` and no count).
#'
#' @param df A data frame to render, optionally carrying the attributes
#'   `truncated` (logical) and `n_discarded` (integer).
#' @param header Single pre-formatted string, passed verbatim to `cat()`.
#' @param more_fmt A `sprintf` format taking one `%d`, used only when `df` is
#'   flagged truncated.
#' @return `invisible(NULL)`.
#' @keywords internal
#' @noRd
.cat_preview_block <- function(df, header, more_fmt) {
	cat(header)
	.print_catt_tbl(df)
	if (isTRUE(attr(df, "truncated"))) {
		n_discarded <- attr(df, "n_discarded")
		if (length(n_discarded) != 1L) {
			stop(
				".cat_preview_block(): `truncated` is TRUE but `n_discarded` ",
				"is missing or not a scalar. This is a programmer-side ",
				"contract violation -- please report at ",
				"https://github.com/gregfaletto/fetwfePackage/issues.",
				call. = FALSE
			)
		}
		cat(sprintf(more_fmt, n_discarded))
	}
	cat("\n")
	invisible(NULL)
}

#' @title Render the Model Details block
#'
#' @description
#' Renders the header, five dimension rows, and (when `show_lambda` is `TRUE`)
#' the two bridge-selection rows for `.print_estimator_output()` and
#' `.print_summary_estimator_output()`.
#'
#' @details
#' `info` is a named list (never positional scalars) so same-typed integer
#' dimensions cannot be silently transposed. The summary caller passes
#' `object$model_info` (extra fields ignored); the print caller maps fit slot
#' `lambda_star_model_size` to `model_size`.
#'
#' Validation checks `length(info[[nm]]) == 1L` (not name presence) with exact
#' `[[` indexing: `list(N = NULL)` retains the name `"N"`, and
#' `sprintf("%d", NULL)` would silently omit the row; `[[` avoids `$` partial
#' matching against extra fields.
#'
#' @param info Named list with `N`, `T`, `G`, `d`, `p`, plus `model_size` and
#'   `lambda_star` when `show_lambda` is `TRUE`. Extra names are ignored.
#' @param show_lambda Logical; render the `Selected size` / `Lambda*` rows.
#' @return `invisible(NULL)`.
#' @keywords internal
#' @noRd
.cat_model_details <- function(info, show_lambda) {
	required <- c("N", "T", "G", "d", "p")
	if (show_lambda) {
		required <- c(required, "model_size", "lambda_star")
	}
	is_usable <- vapply(
		required,
		function(nm) length(info[[nm]]) == 1L,
		logical(1)
	)
	if (!all(is_usable)) {
		stop(
			".cat_model_details(): missing or non-scalar field(s): ",
			paste(required[!is_usable], collapse = ", "),
			". This is a programmer-side contract violation -- please report ",
			"at https://github.com/gregfaletto/fetwfePackage/issues.",
			call. = FALSE
		)
	}
	cat("Model Details:\n")
	cat(sprintf("  Units (N)           : %d\n", info[["N"]]))
	cat(sprintf("  Time periods (T)    : %d\n", info[["T"]]))
	cat(sprintf("  Treated cohorts (G) : %d\n", info[["G"]]))
	cat(sprintf("  Covariates (d)      : %d\n", info[["d"]]))
	cat(sprintf("  Features (p)        : %d\n", info[["p"]]))
	if (show_lambda) {
		cat(sprintf("  Selected size       : %d\n", info[["model_size"]]))
		cat(sprintf("  Lambda*             : %.4f\n", info[["lambda_star"]]))
	}
	invisible(NULL)
}

#' @title Consolidated body of `print.<class>`
#'
#' @description
#' The per-class methods differ in (a) the header banner, (b) whether the
#' `Selected:` row appears under the Overall-ATT block, (c) whether the
#' `Selected size` / `Lambda*` rows appear in Model Details, and (d) whether
#' the event-study preview section is rendered (`include_event_study`). All
#' four are passed in by the caller; the helper renders the full output.
#'
#' @param x The fit object.
#' @param header Single string containing the title line plus its `====`
#'   divider plus two trailing newlines (e.g.
#'   `"Foo Results\n===\n\n"`). Passed verbatim to `cat()`. The
#'   title-versus-divider length relationship is inconsistent across the
#'   classes, so the helper does not compute the divider -- each per-class
#'   wrapper passes its full banner as a literal string.
#' @param show_att_selected Logical; if `TRUE`, render the
#'   `Selected:` row under the Overall ATT block.
#' @param show_lambda Logical; if `TRUE`, render `Selected size:` and
#'   `Lambda*:` rows under Model Details.
#' @param max_cohorts Integer; the pre-resolved option value. The wrapper
#'   resolves the per-class option key (`fetwfe.max_cohorts` etc.) and passes
#'   the integer.
#' @param order_by Character; pre-validated (via `match.arg()` in the
#'   wrapper) one of `"cohort"`, `"estimate"`, `"abs_estimate"`,
#'   `"pvalue"`, `"none"`.
#' @param show_internal Logical; if `TRUE`, render the `Internal Details:`
#'   block (X dims / y length / SEs computed). Passed through from the
#'   wrapper's `show_internal` argument.
#' @param max_event_times Integer; maximum number of event-study rows to
#'   render when `include_event_study` is `TRUE`.
#' @param include_event_study Logical; if `TRUE`, compute and render the
#'   event-study preview block (`FALSE` for `twfeCovs`).
#' @param ... Currently ignored (accepted for S3-method-arg compatibility).
#' @return `invisible(x)`.
#' @keywords internal
#' @noRd
.print_estimator_output <- function(
	x,
	header,
	show_att_selected,
	show_lambda,
	max_cohorts,
	order_by,
	show_internal,
	max_event_times,
	include_event_study = TRUE,
	...
) {
	cat(header)

	## Overall ATT
	ci_pct <- 100 * (1 - x$alpha)
	att_ci <- .att_wald_ci(x$att_hat, x$att_se, x$alpha)
	ci_low <- att_ci[1]
	ci_high <- att_ci[2]
	cat(sprintf(
		"Overall Average Treatment Effect (ATT):\n  Estimate:   %.4f\n",
		x$att_hat
	))
	cat(sprintf(
		"  Std. Error%s: %.4f\n",
		.se_qualifier(x$se_type, x$indep_counts_used),
		x$att_se
	))
	if (!is.null(x$att_p_value) && !is.na(x$att_p_value)) {
		cat(sprintf("  P-value:    %.4g\n", x$att_p_value))
	} else {
		cat("  P-value:    NA\n")
	}
	if (show_att_selected) {
		cat(sprintf("  Selected:   %s\n", x$att_selected))
	}
	cat(sprintf(
		"  %.0f%% CI:    [%.4f, %.4f]\n\n",
		ci_pct,
		ci_low,
		ci_high
	))

	## Cohort effects
	# Label from `x$catt_band_applied`, not `ci_type` (see `.band_label()`).
	catt_band_label <- .band_label(x$catt_band_applied)
	catt_df <- .truncate_catt(x$catt_df, max_cohorts, order_by)
	.cat_preview_block(
		catt_df,
		sprintf(
			"Cohort Average Treatment Effects (CATT) [%s %.0f%% CI]:\n",
			catt_band_label,
			ci_pct
		),
		"  ... and %d more cohorts.\n"
	)

	# One caveat under CATT preview (its p >= N*T under-coverage claim applies
	# to both previews even when their band labels differ).
	highdim_notice <- .highdim_notice_from_fit(x)
	if (!is.null(highdim_notice)) {
		cat(highdim_notice)
	}
	single_unit_notice <- .single_unit_notice_from_fit(x)
	if (!is.null(single_unit_notice)) {
		cat(single_unit_notice)
	}

	# Event-study effects: let `eventStudy()` errors propagate rather than
	# swallowing them (#174); `include_event_study = FALSE` for `twfeCovs`.
	# `.event_study_quiet()` muffles only `fetwfe_highdim_postselection_band`
	# (already shown above); everything else propagates.
	es <- if (isTRUE(include_event_study)) .event_study_quiet(x) else NULL
	if (!is.null(es) && nrow(es) > 0L) {
		es_preview <- .truncate_event_study(es, max_event_times)
		.cat_preview_block(
			es_preview,
			sprintf(
				"Event-Study Average Treatment Effects (per event time) [%s %.0f%% CI]:\n",
				# Labeled from `es_preview`'s own `band_applied` attribute
				# (preserved by `.truncate_event_study()`), not `catt_band_applied`.
				.band_label(attr(es_preview, "band_applied")),
				ci_pct
			),
			"  ... and %d more event times.\n"
		)
	}

	## Model info
	.cat_model_details(
		list(
			N = x$N,
			T = x$T,
			G = x$G,
			d = x$d,
			p = x$p,
			model_size = x$lambda_star_model_size,
			lambda_star = x$lambda_star
		),
		show_lambda
	)

	if (show_internal) {
		internal <- x[["internal"]]
		cat("\nInternal Details:\n")
		cat(
			"  X dims     :",
			paste(dim(internal[["X_ints"]]), collapse = " x "),
			"\n"
		)
		cat("  y length   :", length(internal[["y"]]), "\n")
		cat("  SEs computed:", internal[["calc_ses"]], "\n")
	}

	invisible(x)
}

#' @title Consolidated body of `summary.<class>`
#'
#' @description
#' Builds the summary list whose `print` method is dispatched on
#' `output_class`. The per-class summaries differ in (a) the assigned class
#' name, (b) whether `att_selected` appears between `att` and `catt`, and (c)
#' whether `lambda_star` / `model_size` appear inside `model_info` between `p`
#' and `sig_eps_sq`.
#'
#' **List-key ordering is contractual.** `att_selected` (when present)
#' must come between `att` and `catt`; `lambda_star` / `model_size`
#' (when present) must come between `p` and `sig_eps_sq` inside
#' `model_info`. The snapshot tests do not catch ordering drift
#' (they access by name, not by position), but downstream users who
#' deparse the structure or write order-sensitive tests would see it.
#' The implementation builds the full union list and reorders via
#' a name-vector selection to keep a single source of truth.
#'
#' @param object The fit object.
#' @param output_class Character; set as the class of the returned list.
#' @param include_att_selected Logical; if `TRUE`, include
#'   `att_selected = object$att_selected` between `att` and
#'   `catt`.
#' @param include_lambda Logical; if `TRUE`, include
#'   `lambda_star` and `model_size` between `p` and `sig_eps_sq`
#'   inside `model_info`.
#' @param full_catt Logical; passed through from the wrapper's
#'   `full_catt` argument. If `TRUE`, the un-truncated `catt_df`
#'   appears; otherwise the helper truncates to the first 20
#'   rows.
#' @return A list with class set to `output_class`.
#' @keywords internal
#' @noRd
.summary_estimator_output <- function(
	object,
	output_class,
	include_att_selected,
	include_lambda,
	full_catt,
	max_event_times = 20L,
	include_event_study = TRUE
) {
	# Compute event-study on demand (same strict propagation and `.event_study_quiet()`
	# muffle as `.print_estimator_output()`).
	es <- if (isTRUE(include_event_study)) .event_study_quiet(object) else NULL
	event_study <- if (is.null(es) || nrow(es) == 0L) {
		NULL
	} else {
		.truncate_event_study(es, max_event_times = max_event_times)
	}

	out <- list(
		att = c(
			estimate = object$att_hat,
			se = object$att_se,
			p_value = object$att_p_value
		),
		att_selected = object$att_selected,
		catt = if (full_catt) {
			object$catt_df
		} else {
			.truncate_catt(object$catt_df, max_cohorts = 20)
		},
		event_study = event_study,
		model_info = list(
			N = object$N,
			T = object$T,
			G = object$G,
			R = object$G,
			d = object$d,
			p = object$p,
			lambda_star = object$lambda_star,
			model_size = object$lambda_star_model_size,
			sig_eps_sq = object$sig_eps_sq,
			sig_eps_c_sq = object$sig_eps_c_sq
		),
		alpha = object$alpha,
		se_type = object$se_type,
		indep_counts_used = object$indep_counts_used,
		ci_type = object$ci_type,
		# Normalized via `isTRUE()` so missing slot -> FALSE (not NULL);
		# event-study carries `attr(., "band_applied")` on `event_study`.
		catt_band_applied = isTRUE(object$catt_band_applied),
		# Resolved here while the fit is still in hand (`summary.<class>` has
		# no top-level p / N / T or `calc_ses`).
		highdim_band_notice = .highdim_notice_from_fit(object),
		single_unit_notice = .single_unit_notice_from_fit(object)
	)

	keep <- c(
		"att",
		if (include_att_selected) "att_selected",
		"catt",
		"event_study",
		"model_info",
		"alpha",
		"se_type",
		"indep_counts_used",
		"ci_type",
		"catt_band_applied",
		# Whitelist (`out[keep]` silently drops any field not listed here).
		"highdim_band_notice",
		"single_unit_notice"
	)
	out <- out[keep]

	out$model_info <- out$model_info[c(
		"N",
		"T",
		"G",
		"R",
		"d",
		"p",
		if (include_lambda) c("lambda_star", "model_size"),
		"sig_eps_sq",
		"sig_eps_c_sq"
	)]

	structure(out, class = output_class)
}

#' @title Consolidated body of `print.summary.<class>`
#'
#' @description
#' The per-class methods differ only in (a) the header banner, (b) whether
#' the `Selected:` line appears under the one-line ATT, and (c) whether
#' the `Selected size` / `Lambda*` rows appear under Model Details.
#' All three are passed in by the caller.
#'
#' Reads `lambda_star` / `model_size` from `x$model_info$...` (the
#' nested summary-list shape produced by
#' `.summary_estimator_output()`), NOT from the top-level
#' `lambda_star_model_size` / `lambda_star` slots that
#' `.print_estimator_output()` reads.
#'
#' @param x A summary object.
#' @param header Single string containing the title plus its
#'   `===` divider plus two trailing newlines, verbatim. Same
#'   shape as in `.print_estimator_output()`.
#' @param show_att_selected Logical; if `TRUE`, render
#'   `Selected: <value>` after the one-line Overall ATT. Spacing matches
#'   the existing snapshots: one blank line after the Overall ATT line.
#' @param show_lambda Logical; if `TRUE`, render `Selected size:` and
#'   `Lambda*:` rows under Model Details.
#' @return `invisible(x)`.
#' @keywords internal
#' @noRd
.print_summary_estimator_output <- function(
	x,
	header,
	show_att_selected,
	show_lambda
) {
	cat(header)

	ci_pct <- 100 * (1 - x$alpha)
	# Label each preview from its own applied-signal (see `.band_label()`).
	catt_band_label <- .band_label(x$catt_band_applied)
	att_ci <- .att_wald_ci(x$att["estimate"], x$att["se"], x$alpha)
	ci_low <- att_ci[1]
	ci_high <- att_ci[2]
	p_val <- x$att["p_value"]
	p_str <- if (is.na(p_val)) "NA" else sprintf("%.4g", p_val)
	se_label <- paste0("SE", .se_qualifier(x$se_type, x$indep_counts_used))
	cat(sprintf(
		"Overall ATT: %.4f  (%s = %.4f, p = %s, %.0f%% CI = [%.4f, %.4f])\n",
		x$att["estimate"],
		se_label,
		x$att["se"],
		p_str,
		ci_pct,
		ci_low,
		ci_high
	))
	if (show_att_selected) {
		cat(sprintf("Selected: %s\n\n", x$att_selected))
	} else {
		cat("\n")
	}

	.cat_preview_block(
		x$catt,
		sprintf(
			"CATT (preview) [%s %.0f%% CI]:\n",
			catt_band_label,
			ci_pct
		),
		"  ... + %d more cohorts.\n"
	)

	# Renders the string resolved by `.summary_estimator_output()` (no gating
	# here); `is.null()` guards absent/NULL notice.
	if (!is.null(x$highdim_band_notice)) {
		cat(x$highdim_band_notice)
	}
	if (!is.null(x$single_unit_notice)) {
		cat(x$single_unit_notice)
	}

	# Cached by `.summary_estimator_output()`; NULL means empty (e.g., G = 0) or
	# skipped (`include_event_study = FALSE`).
	if (!is.null(x$event_study)) {
		.cat_preview_block(
			x$event_study,
			sprintf(
				"Event Study (preview) [%s %.0f%% CI]:\n",
				# Labeled from the cached frame's own `band_applied` attribute.
				.band_label(attr(x$event_study, "band_applied")),
				ci_pct
			),
			"  ... + %d more event times.\n"
		)
	}

	## Model info
	.cat_model_details(x$model_info, show_lambda)

	invisible(x)
}
