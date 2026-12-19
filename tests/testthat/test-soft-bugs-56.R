# .assemble_event_study_df() SE-masking, sum(cohort_probs_overall) < 1 - 1e-6
# guards in variance helpers, and idCohorts() error-message paren balance.

test_that(".assemble_event_study_df masks zero and negative SEs to NA p-value", {
	out <- fetwfe:::.assemble_event_study_df(
		event_times = 0:3,
		n_cohorts = c(2L, 2L, 1L, 1L),
		estimates = c(0.5, -0.3, 0.2, 0.1),
		ses = c(0.2, 0, -0.1, 0.15),
		z = stats::qnorm(0.975),
		# band_applied is required; FALSE matches pointwise Wald bounds here.
		band_applied = FALSE
	)
	expect_false(is.na(out$p_value[1]))
	expect_false(is.na(out$p_value[4]))
	# Negative SE is unreachable from sqrt(); tests the defensive mask.
	expect_true(is.na(out$p_value[2]))
	expect_true(is.na(out$p_value[3]))
})

.minimal_ols_call <- function(cohort_probs_overall) {
	fetwfe:::getSecondVarTermOLS(
		psi_mat = matrix(c(0.5, 0.5, 0, 0, 0, 1), nrow = 3, ncol = 2),
		tes = c(1, 2, 3),
		cohort_probs_overall = cohort_probs_overall,
		num_treats = 3L,
		N = 100L,
		T = 3L,
		G = 2L
	)
}

test_that("getSecondVarTermOLS fires the post-fix guard for sums in the new rejection band", {
	cpo <- c(0.5, 0.5 - 5e-7)
	stopifnot(abs(sum(cpo) - (1 - 5e-7)) < 1e-12)
	expect_error(
		.minimal_ols_call(cpo),
		"1 - 1e-06",
		fixed = TRUE
	)
})

test_that("getSecondVarTermOLS does NOT fire on sums inside the old (loose) band but outside the new (loose) one", {
	# 1 - 5e-6 lies outside [1 - 1e-6, 1) (was inside old 1e-5 band); must pass.
	cpo <- c(0.5, 0.5 - 5e-6)
	stopifnot(abs(sum(cpo) - (1 - 5e-6)) < 1e-12)
	expect_silent(.minimal_ols_call(cpo))
})

.minimal_fetwfe_call <- function(cohort_probs_overall) {
	d_inv <- fetwfe:::genInvTwoWayFusionTransformMat(
		n_vars = 3L,
		first_inds = c(1L, 3L),
		G = 2L
	)
	fetwfe:::getSecondVarTermDataApp(
		sel_treat_inds_shifted = 1:3,
		cohort_probs_overall = cohort_probs_overall,
		first_inds = c(1L, 3L),
		theta_hat_treat_sel = c(0.1, 0.2, 0.3),
		num_treats = 3L,
		N = 100L,
		T = 3L,
		G = 2L,
		d_inv_treat_sel = d_inv
	)
}

test_that("getSecondVarTermDataApp fires the new symmetric guard for sums in the new rejection band", {
	cpo <- c(0.5, 0.5 - 5e-7)
	expect_error(
		.minimal_fetwfe_call(cpo),
		"1 - 1e-06",
		fixed = TRUE
	)
})

test_that("getSecondVarTermDataApp does NOT fire for sums outside the new rejection band", {
	cpo <- c(0.5, 0.5 - 5e-6)
	expect_silent(.minimal_fetwfe_call(cpo))
})

test_that("idCohorts unbalanced-panel error message has balanced parens", {
	df <- data.frame(
		unit = c("A", "A", "A", "B", "B"),
		time = c(1, 2, 3, 1, 2),
		treat = c(0, 0, 1, 0, 1)
	)
	err <- tryCatch(
		fetwfe:::idCohorts(
			df = df,
			time_var = "time",
			unit_var = "unit",
			treat_var = "treat"
		),
		error = function(e) conditionMessage(e)
	)
	expect_match(err, "Panel does not appear to be balanced")
	# gsub() counting avoids gregexpr()'s -1-on-no-match return.
	expect_equal(
		nchar(gsub("[^(]", "", err)),
		nchar(gsub("[^)]", "", err))
	)
})
