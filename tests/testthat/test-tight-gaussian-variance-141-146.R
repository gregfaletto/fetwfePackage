# Tight Gaussian variance default sqrt(att_var_1 + att_var_2 + att_var_3) vs.
# conservative Cauchy-Schwarz bound, internal$variance_components slots, and 95% CI coverage.

skip_on_cran()

test_that("default `att_se` is the tight Gaussian variance sqrt(V1 + V2 + V3)", {
	# Omit indep_counts so the same-data path (where se_type matters) runs.
	set.seed(141)
	sim_coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 141
	)
	sim <- simulateData(
		sim_coefs,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 141
	)

	res <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		q = 0.5
	)

	expect_false(res$indep_counts_used)
	expect_identical(res$se_type, "default")

	vc <- res$internal$variance_components
	expect_true(is.list(vc))
	expect_true(is.finite(vc$att_var_1))
	expect_true(is.finite(vc$att_var_2))
	expect_true(is.finite(vc$att_var_3))
	expect_gt(vc$att_var_1, 0)
	expect_gt(vc$att_var_2, 0)
	expect_gt(vc$att_var_3, 0)

	expected_default <- sqrt(vc$att_var_1 + vc$att_var_2 + vc$att_var_3)
	expect_equal(res$att_se, expected_default, tolerance = 1e-12)
})

test_that("se_type = 'conservative' recovers the Cauchy-Schwarz bound (pre-v1.12.0 default)", {
	set.seed(141)
	sim_coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 141
	)
	sim <- simulateData(
		sim_coefs,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 141
	)

	common_args <- list(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		q = 0.5
	)

	res_def <- do.call(fetwfe, common_args)
	res_cons <- do.call(fetwfe, c(common_args, list(se_type = "conservative")))

	expect_identical(res_def$se_type, "default")
	expect_identical(res_cons$se_type, "conservative")

	expect_equal(res_def$att_hat, res_cons$att_hat)
	expect_equal(res_def$catt_hats, res_cons$catt_hats)

	vc <- res_cons$internal$variance_components
	expected_cons <- sqrt(vc$att_var_1 + vc$att_var_3) + sqrt(vc$att_var_2)
	expect_equal(res_cons$att_se, expected_cons, tolerance = 1e-12)

	expect_gt(res_cons$att_se, res_def$att_se)
})

test_that("variance_components block exposes paper-notation V_1, V_2, V_3, and tilde_v_N family", {
	set.seed(141)
	sim_coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 141
	)
	sim <- simulateData(
		sim_coefs,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 141
	)

	res <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		q = 0.5
	)

	vc <- res$internal$variance_components
	expected_slots <- c(
		"att_var_1",
		"att_var_2",
		"att_var_3",
		"V_1",
		"V_2",
		"V_3",
		"tilde_v_N",
		"hat_v_N",
		"tilde_v_N_C",
		"tilde_v_N_C_pi_hat",
		"tilde_v_N_C_pi_hat_cons",
		"tilde_v_N_cons",
		"se_type",
		"indep_counts_used"
	)
	expect_true(setequal(names(vc), expected_slots))

	expect_equal(vc$V_1, res$N * vc$att_var_1)
	expect_equal(vc$V_2, res$N * vc$att_var_2)
	expect_equal(vc$V_3, res$N * vc$att_var_3)

	expect_equal(vc$hat_v_N, res$T * vc$tilde_v_N)

	expect_equal(res$att_se, sqrt(vc$tilde_v_N / res$N), tolerance = 1e-12)

	var_13 <- vc$att_var_1 + vc$att_var_3
	expect_equal(vc$tilde_v_N_C, res$N * var_13)
	expect_equal(vc$tilde_v_N_C_pi_hat, res$N * (var_13 + vc$att_var_2))
	expect_equal(
		vc$tilde_v_N_C_pi_hat_cons,
		res$N * (sqrt(var_13) + sqrt(vc$att_var_2))^2
	)
	expect_equal(vc$tilde_v_N_cons, vc$tilde_v_N_C_pi_hat_cons)

	expect_identical(vc$se_type, "default")
	expect_false(vc$indep_counts_used)
})

test_that("variance_components block: conservative se_type swaps the headline tilde_v_N", {
	set.seed(141)
	sim_coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 141
	)
	sim <- simulateData(
		sim_coefs,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 141
	)

	res_def <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		q = 0.5
	)
	res_cons <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		q = 0.5,
		se_type = "conservative"
	)

	vc_def <- res_def$internal$variance_components
	vc_cons <- res_cons$internal$variance_components

	expect_equal(vc_def$tilde_v_N, vc_def$tilde_v_N_C_pi_hat)
	expect_equal(vc_cons$tilde_v_N, vc_cons$tilde_v_N_C_pi_hat_cons)

	expect_equal(vc_def$att_var_1, vc_cons$att_var_1)
	expect_equal(vc_def$att_var_2, vc_cons$att_var_2)
	expect_equal(vc_def$att_var_3, vc_cons$att_var_3)
	expect_equal(vc_def$V_1, vc_cons$V_1)
	expect_equal(vc_def$V_2, vc_cons$V_2)
	expect_equal(vc_def$V_3, vc_cons$V_3)
	expect_equal(vc_def$tilde_v_N_C, vc_cons$tilde_v_N_C)
	expect_equal(vc_def$tilde_v_N_C_pi_hat, vc_cons$tilde_v_N_C_pi_hat)
	expect_equal(
		vc_def$tilde_v_N_C_pi_hat_cons,
		vc_cons$tilde_v_N_C_pi_hat_cons
	)
})

test_that("variance_components block: indep_counts path uses tight formula regardless of se_type", {
	set.seed(141)
	sim_coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 141
	)
	sim <- simulateData(
		sim_coefs,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 141
	)

	# fetwfeWithSimulatedData() passes sim$indep_counts.
	res_def <- fetwfeWithSimulatedData(sim, q = 0.5)
	res_cons <- fetwfeWithSimulatedData(
		sim,
		q = 0.5,
		se_type = "conservative"
	)

	expect_true(res_def$indep_counts_used)
	expect_true(res_cons$indep_counts_used)

	expect_equal(res_def$att_se, res_cons$att_se)

	# Metadata still records se_type even though indep_counts uses the tight formula.
	expect_identical(res_def$internal$variance_components$se_type, "default")
	expect_identical(
		res_cons$internal$variance_components$se_type,
		"conservative"
	)
})

test_that("variance_components block: q >= 1 path returns NA-filled slots", {
	set.seed(141)
	sim_coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 141
	)
	sim <- simulateData(
		sim_coefs,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 141
	)

	res <- fetwfeWithSimulatedData(sim, q = 1)
	expect_true(is.na(res$att_se))

	vc <- res$internal$variance_components
	expect_true(is.na(vc$att_var_1))
	expect_true(is.na(vc$att_var_2))
	expect_true(is.na(vc$att_var_3))
	expect_true(is.na(vc$V_1))
	expect_true(is.na(vc$V_2))
	expect_true(is.na(vc$V_3))
	expect_true(is.na(vc$tilde_v_N))
	expect_true(is.na(vc$hat_v_N))
	expect_true(is.na(vc$tilde_v_N_C))
	expect_true(is.na(vc$tilde_v_N_C_pi_hat))
	expect_true(is.na(vc$tilde_v_N_C_pi_hat_cons))
	expect_true(is.na(vc$tilde_v_N_cons))
})

test_that("etwfe, betwfe, twfeCovs all expose the variance_components block", {
	set.seed(141)
	sim_coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 141
	)
	sim <- simulateData(
		sim_coefs,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 141
	)

	fits <- list(
		fetwfe = fetwfeWithSimulatedData(sim, q = 0.5),
		etwfe = etwfeWithSimulatedData(sim),
		betwfe = suppressWarnings(betwfeWithSimulatedData(sim, q = 0.5)),
		twfeCovs = twfeCovsWithSimulatedData(sim)
	)

	for (cls in names(fits)) {
		vc <- fits[[cls]]$internal$variance_components
		expect_true(
			is.list(vc),
			info = paste0(cls, ": variance_components is not a list")
		)
		expected_slots <- c(
			"att_var_1",
			"att_var_2",
			"att_var_3",
			"V_1",
			"V_2",
			"V_3",
			"tilde_v_N",
			"hat_v_N",
			"tilde_v_N_C",
			"tilde_v_N_C_pi_hat",
			"tilde_v_N_C_pi_hat_cons",
			"tilde_v_N_cons",
			"se_type",
			"indep_counts_used"
		)
		expect_true(
			setequal(names(vc), expected_slots),
			info = paste0(cls, ": variance_components slot list mismatch")
		)
	}
})

# 95% CI coverage check via etwfe() (no bridge shrinkage); omit indep_counts
# so "conservative" differs from default.
test_that("tight Gaussian default delivers near-nominal 95% CI coverage on simulated data", {
	skip_on_cran()

	n_reps <- 60
	N_per <- 500
	covered_default <- logical(n_reps)
	covered_conservative <- logical(n_reps)
	att_ses_default <- numeric(n_reps)
	att_ses_conservative <- numeric(n_reps)
	att_hats <- numeric(n_reps)
	true_atts <- numeric(n_reps)

	z <- qnorm(0.975)
	for (i in seq_len(n_reps)) {
		seed_i <- 1000L + i
		coefs <- genCoefs(
			G = 3,
			T = 6,
			d = 2,
			density = 0.5,
			eff_size = 0.5,
			seed = seed_i
		)
		sim <- simulateData(
			coefs,
			N = N_per,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = seed_i
		)

		te_truth <- getTes(coefs)
		ic <- sim$indep_counts
		pi_cond <- ic[2:length(ic)] / sum(ic[2:length(ic)])
		true_att <- sum(te_truth$actual_cohort_tes * pi_cond)

		res_def <- etwfe(
			pdata = sim$pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			covs = sim$covs,
			response = sim$response,
			sig_eps_sq = sim$sig_eps_sq,
			sig_eps_c_sq = sim$sig_eps_c_sq
		)
		res_cons <- etwfe(
			pdata = sim$pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			covs = sim$covs,
			response = sim$response,
			sig_eps_sq = sim$sig_eps_sq,
			sig_eps_c_sq = sim$sig_eps_c_sq,
			se_type = "conservative"
		)

		covered_default[i] <- (true_att >=
			res_def$att_hat - z * res_def$att_se) &&
			(true_att <= res_def$att_hat + z * res_def$att_se)
		covered_conservative[i] <- (true_att >=
			res_cons$att_hat - z * res_cons$att_se) &&
			(true_att <= res_cons$att_hat + z * res_cons$att_se)
		att_ses_default[i] <- res_def$att_se
		att_ses_conservative[i] <- res_cons$att_se
		att_hats[i] <- res_def$att_hat
		true_atts[i] <- true_att
	}

	emp_coverage_default <- mean(covered_default)
	emp_coverage_conservative <- mean(covered_conservative)

	# 0.92 floor allows ~1-sigma binomial noise around 0.95 at n_reps = 60.
	expect_gte(
		emp_coverage_default,
		0.92,
		label = sprintf(
			"default-tight empirical coverage = %.3f (N_per=%d, n_reps=%d, mean att_se=%.4f)",
			emp_coverage_default,
			N_per,
			n_reps,
			mean(att_ses_default)
		)
	)
	expect_lte(
		emp_coverage_default,
		0.995,
		label = sprintf(
			"default-tight empirical coverage = %.3f (suspiciously high)",
			emp_coverage_default
		)
	)
	expect_gte(
		emp_coverage_conservative,
		emp_coverage_default,
		label = sprintf(
			"conservative coverage (%.3f) should be >= default coverage (%.3f)",
			emp_coverage_conservative,
			emp_coverage_default
		)
	)
})

test_that("tight-Gaussian default works when variance components are REML-estimated", {
	skip_if_not_installed("lme4")
	set.seed(141)
	sim_coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 141
	)
	sim <- simulateData(
		sim_coefs,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 141
	)

	res <- suppressWarnings(fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = NA, # force REML estimation via estOmegaSqrtInv()
		sig_eps_c_sq = NA,
		q = 0.5,
		se_type = "default"
	))

	expect_identical(res$se_type, "default")
	expect_true(is.finite(res$sig_eps_sq))
	expect_true(is.finite(res$sig_eps_c_sq))
	expect_gt(res$sig_eps_sq, 0)
	vc <- res$internal$variance_components
	expect_true(all(is.finite(c(vc$att_var_1, vc$att_var_2, vc$att_var_3))))
	expect_true(is.finite(res$att_se))
	expect_gt(res$att_se, 0)
	expect_equal(
		res$att_se,
		sqrt(vc$att_var_1 + vc$att_var_2 + vc$att_var_3),
		tolerance = 1e-10
	)
})
