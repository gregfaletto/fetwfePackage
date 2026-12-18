library(testthat)
library(fetwfe)

# Regression checks for the empty-support simultaneousCIs() branch and the
# K = 1 Sigma_2 identity between .assemble_joint_cov_var2() and
# getSecondVarTermOLS().

# Zero true effects + high noise so selection zeroes every treatment effect;
# q = 0.5 keeps calc_ses = TRUE to reach the empty-support branch.
.deg_sim_225 <- local({
	sc <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 0, seed = 1)
	simulateData(sc, N = 60, sig_eps_sq = 5, sig_eps_c_sq = 1, seed = 1)
})

.deg_fit_225 <- suppressMessages(fetwfe(
	pdata = .deg_sim_225$pdata,
	time_var = .deg_sim_225$time_var,
	unit_var = .deg_sim_225$unit_var,
	treatment = .deg_sim_225$treatment,
	covs = .deg_sim_225$covs,
	response = .deg_sim_225$response,
	sig_eps_sq = .deg_sim_225$sig_eps_sq,
	sig_eps_c_sq = .deg_sim_225$sig_eps_c_sq,
	q = 0.5,
	verbose = FALSE
))

test_that("simultaneousCIs() K=0 degenerate branch returns collapsed point bands (#225)", {
	skip_if_not_installed("mvtnorm")

	# Confirm empty treatment support with calc_ses = TRUE.
	expect_true(all(.deg_fit_225$beta_hat[.deg_fit_225$treat_inds] == 0))
	expect_true(.deg_fit_225$calc_ses)

	G <- .deg_fit_225$G
	T_ <- .deg_fit_225$T
	num_treats <- length(.deg_fit_225$treat_inds)
	expected_K <- c(
		event_study = T_ - 1L,
		cohort = G,
		all_post_treatment = num_treats
	)

	for (fam in c("event_study", "cohort", "all_post_treatment")) {
		expect_message(
			sci <- simultaneousCIs(.deg_fit_225, family = fam),
			"zeroed out every treatment effect",
			fixed = TRUE
		)
		expect_s3_class(sci, "simultaneous_cis")
		expect_identical(sci$K, as.integer(expected_K[[fam]]))

		# Pin ci schema on the fixed-p arm; the high-dim arm is checked in
		# test-degenerate-band-policy-429.R.
		expect_identical(
			names(sci$ci),
			c(
				"effect",
				"estimate",
				"simultaneous_ci_low",
				"simultaneous_ci_high",
				"pointwise_ci_low",
				"pointwise_ci_high"
			),
			info = fam
		)

		expect_true(all(sci$ci$estimate == 0))
		expect_equal(sci$critical_value, sci$pointwise_critical_value)
		expect_equal(sci$critical_value, qnorm(1 - sci$alpha / 2))
		expect_equal(sci$ci$simultaneous_ci_low, sci$ci$estimate)
		expect_equal(sci$ci$simultaneous_ci_high, sci$ci$estimate)
		expect_equal(sci$ci$pointwise_ci_low, sci$ci$estimate)
		expect_equal(sci$ci$pointwise_ci_high, sci$ci$estimate)
		expect_true(all(is.na(sci$adjusted_p_values)))
	}
})

# K = 1 Sigma_2 identity on etwfe (where d_inv = I): scalar getSecondVarTermOLS
# vs. the [1, 1] entry of .assemble_joint_cov_var2().
.var2_sim_225 <- local({
	sc <- genCoefs(G = 3, T = 5, d = 2, density = 0.6, eff_size = 2, seed = 11)
	simulateData(sc, N = 150, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 11)
})

.var2_fit_225 <- suppressMessages(etwfe(
	pdata = .var2_sim_225$pdata,
	time_var = .var2_sim_225$time_var,
	unit_var = .var2_sim_225$unit_var,
	treatment = .var2_sim_225$treatment,
	covs = .var2_sim_225$covs,
	response = .var2_sim_225$response,
	sig_eps_sq = .var2_sim_225$sig_eps_sq,
	sig_eps_c_sq = .var2_sim_225$sig_eps_c_sq,
	verbose = FALSE
))

test_that(".assemble_joint_cov_var2 (K=1) matches getSecondVarTermOLS on an event time (#225)", {
	fit <- .var2_fit_225
	G <- fit$G
	T_ <- fit$T
	N <- fit$N
	num_treats <- length(fit$treat_inds)
	tes <- fit$beta_hat[fit$treat_inds]
	cpo <- fit$cohort_probs_overall

	offs <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		fit,
		G = G,
		T = T_
	)
	first_inds <- offs$first_inds
	coi <- offs$cohort_offsets_int
	Sigma_pi_hat <- fetwfe:::.multinomial_cov(cpo[1:G])

	# Require |V_e| > 1 so Sigma_2 is non-zero (single-cohort event times give 0).
	e <- 0L
	V_e <- which(coi <= T_ - e)
	expect_gt(length(V_e), 1L)

	psi_e_mat <- matrix(0, nrow = num_treats, ncol = G)
	for (g in V_e) {
		psi_e_mat[first_inds[g] + e, g] <- 1
	}
	masked_probs <- numeric(G)
	masked_probs[V_e] <- cpo[V_e]
	v2_scalar <- fetwfe:::getSecondVarTermOLS(
		psi_mat = psi_e_mat,
		tes = tes,
		cohort_probs_overall = masked_probs,
		num_treats = num_treats,
		N = N,
		T = T_,
		G = G
	)

	J_e <- fetwfe:::.build_jacobian(
		cohort_probs_overall = cpo,
		G = G,
		d_inv_treat_sel = diag(num_treats),
		mode = "per_effect_masked",
		V_e = V_e,
		first_inds = first_inds,
		e = e
	)
	v2_joint <- fetwfe:::.assemble_joint_cov_var2(
		J_list = list(J_e),
		theta_sel = tes,
		Sigma_pi_hat = Sigma_pi_hat,
		N = N,
		T = T_
	)

	expect_equal(dim(v2_joint), c(1L, 1L))
	expect_equal(v2_joint[1, 1], v2_scalar)
	expect_gt(v2_scalar, 0)
})
