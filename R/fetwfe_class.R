#' @title Fused Extended Two-Way Fixed Effects Output Class
#' @description S3 class for the output of \code{fetwfe()}.
#' @name fetwfe-class
NULL

#' @export
coef.fetwfe <- function(object, ...) {
	.check_for_coef(object)
	object$beta_hat
}

#' @export
print.fetwfe <- function(
	x,
	max_cohorts = getOption("fetwfe.max_cohorts", 10),
	order_by = c("cohort", "estimate", "abs_estimate", "pvalue", "none"),
	show_internal = FALSE,
	max_event_times = getOption("fetwfe.max_event_times", 10),
	...
) {
	.print_estimator_output(
		x,
		header = "Fused Extended Two-Way Fixed Effects Results\n===========================================\n\n",
		show_att_selected = TRUE,
		show_lambda = TRUE,
		max_cohorts = max_cohorts,
		order_by = match.arg(order_by),
		show_internal = show_internal,
		max_event_times = max_event_times,
		...
	)
}

#' @export
summary.fetwfe <- function(object, full_catt = FALSE, ...) {
	.summary_estimator_output(
		object,
		output_class = "summary.fetwfe",
		include_att_selected = TRUE,
		include_lambda = TRUE,
		full_catt = full_catt
	)
}

#' @export
print.summary.fetwfe <- function(x, ...) {
	.print_summary_estimator_output(
		x,
		header = "Summary of Fused Extended Two-Way Fixed Effects\n================================================\n\n",
		show_att_selected = TRUE,
		show_lambda = TRUE
	)
}

# Source of truth for `fetwfe` slots; cross-checked against @return docs by
# the doc-slot-parity test.
.EXPECTED_SLOTS_FETWFE <- c(
	"att_hat",
	"att_se",
	"att_p_value",
	"att_selected",
	"catt_hats",
	"catt_ses",
	"cohort_probs",
	"cohort_probs_overall",
	"catt_df",
	"beta_hat",
	"treat_inds",
	"treat_int_inds",
	"sig_eps_sq",
	"sig_eps_c_sq",
	"lambda.max",
	"lambda.max_model_size",
	"lambda.min",
	"lambda.min_model_size",
	"lambda_star",
	"lambda_star_model_size",
	"lambda_selection",
	"cv_folds",
	"cv_seed",
	"N",
	"T",
	"G",
	"R",
	"d",
	"p",
	"alpha",
	"calc_ses",
	"indep_counts_used",
	"se_type",
	"y_mean",
	"response_col_name",
	"time_var",
	"unit_var",
	"treatment",
	"covs",
	"ci_type",
	# Mirrors out-list position in R/utility.R (right after ci_type).
	"catt_band_applied",
	"fusion_structure",
	# Kept in out-list literal so slot name survives when NULL.
	"fusion_matrix",
	"internal"
)

.EXPECTED_INTERNAL_SLOTS_FETWFE <- c(
	"X_ints",
	"y",
	"X_final",
	"y_final",
	"theta_hat",
	"calc_ses",
	"variance_components",
	"first_year",
	# solve(fusion_matrix) (or NULL); read by eventStudy()/simultaneousCIs().
	"d_inv_treat"
)

# Constructor and method-entry contract validator for `fetwfe` objects.
.validate_fetwfe <- function(x) {
	cls <- "fetwfe"
	.stop_if_missing_slots(x, .EXPECTED_SLOTS_FETWFE, cls)
	.stop_if_missing_slots(
		x$internal,
		.EXPECTED_INTERNAL_SLOTS_FETWFE,
		cls,
		where = "internal"
	)
	.check_type_sanity(x, cls, has_alpha = TRUE, has_att_selected = TRUE)
	.check_se_consistency(x, cls)
	.check_selection_consistency(x, cls)
	.check_p_value_na(x, cls)
	.check_catt_df_shape(x, cls)
	.check_ci_band_width(x, cls)
	.check_cohort_probs(x, cls)
	.check_lambda_monotonicity(x, cls)
	.check_c6_dims(x, cls)
	.check_internal_slot_parity(x, "calc_ses", cls)
	invisible(x)
}
