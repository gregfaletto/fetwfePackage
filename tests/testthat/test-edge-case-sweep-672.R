library(testthat)
library(fetwfe)

# Regression tests for edge-case sweep (#672).

test_that("fetwfeWithSimulatedData(sim, gls = FALSE) emits no spurious variance warning (#672)", {
	cf <- genCoefs(G = 2, T = 5, d = 1, density = 0.5, eff_size = 1, seed = 1L)
	sim <- simulateData(
		cf,
		N = 30,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1L
	)

	res <- expect_no_warning(
		fetwfeWithSimulatedData(sim, gls = FALSE, verbose = FALSE)
	)
	expect_s3_class(res, "fetwfe")
	expect_true(is.na(res$sig_eps_sq))
	expect_true(is.na(res$sig_eps_c_sq))

	# Direct fetwfe() calls with explicit variances and gls = FALSE still warn.
	expect_warning(
		fetwfe(
			pdata = sim$pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			response = sim$response,
			covs = sim$covs,
			sig_eps_sq = sim$sig_eps_sq,
			sig_eps_c_sq = sim$sig_eps_c_sq,
			gls = FALSE,
			verbose = FALSE
		),
		"ignored when `gls = FALSE`",
		fixed = TRUE
	)

	expect_error(
		fetwfeWithSimulatedData(sim, gls = NA),
		"fetwfe(): `gls` must be a single logical (TRUE or FALSE).",
		fixed = TRUE
	)
})

test_that("genCoefs(), genCoefsCore(), simulateData(), and simulateDataCore() reject fractional dims, NA flags, and fractional interaction indices (#672)", {
	cf <- genCoefs(G = 2, T = 5, d = 1, density = 0.5, eff_size = 1, seed = 1L)

	for (fn in list(genCoefs, genCoefsCore)) {
		e_g <- expect_no_warning(tryCatch(
			fn(G = 2.5, T = 5, d = 1, density = 0.5, eff_size = 1, seed = 1L),
			error = identity
		))
		expect_match(msg_of(e_g), "integer", fixed = TRUE)
		expect_null(call_of(e_g))

		e_t <- expect_no_warning(tryCatch(
			fn(G = 2, T = 5.5, d = 1, density = 0.5, eff_size = 1, seed = 1L),
			error = identity
		))
		expect_match(msg_of(e_t), "integer", fixed = TRUE)
		expect_null(call_of(e_t))

		e_d <- expect_no_warning(tryCatch(
			fn(G = 2, T = 5, d = 1.5, density = 0.5, eff_size = 1, seed = 1L),
			error = identity
		))
		expect_match(msg_of(e_d), "integer", fixed = TRUE)
		expect_null(call_of(e_d))
	}

	for (bad_pair in list(c(1.5, 2.5), c(NA_real_, 1), c(3e9, 1))) {
		e_int <- expect_no_warning(tryCatch(
			genCoefs(
				G = 2,
				T = 5,
				d = 2,
				density = 0.5,
				eff_size = 1,
				assignment_type = "multinomial",
				assignment_interactions = list(bad_pair),
				seed = 1L
			),
			error = identity
		))
		expect_s3_class(e_int, "error")
		expect_null(call_of(e_int))
	}

	e_n <- expect_no_warning(tryCatch(
		simulateData(
			cf,
			N = 15.5,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 1L
		),
		error = identity
	))
	expect_identical(msg_of(e_n), "N must be a positive integer value")
	expect_null(call_of(e_n))

	e_grc <- expect_no_warning(tryCatch(
		simulateData(
			cf,
			N = 20,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			guarantee_rank_condition = NA,
			seed = 1L
		),
		error = identity
	))
	expect_identical(
		msg_of(e_grc),
		"simulateData(): `guarantee_rank_condition` must be a single logical (TRUE or FALSE)."
	)
	expect_null(call_of(e_grc))

	e_core_n <- expect_no_warning(tryCatch(
		simulateDataCore(
			N = 15.5,
			T = 5,
			G = 2,
			d = 1,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			beta = cf$beta,
			gen_ints = TRUE,
			seed = 1L
		),
		error = identity
	))
	expect_match(msg_of(e_core_n), "integer", fixed = TRUE)
	expect_null(call_of(e_core_n))

	e_core_grc <- expect_no_warning(tryCatch(
		simulateDataCore(
			N = 20,
			T = 5,
			G = 2,
			d = 1,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			beta = cf$beta,
			guarantee_rank_condition = NA,
			gen_ints = TRUE,
			seed = 1L
		),
		error = identity
	))
	expect_identical(
		msg_of(e_core_grc),
		"simulateDataCore(): `guarantee_rank_condition` must be a single logical (TRUE or FALSE)."
	)
	expect_null(call_of(e_core_grc))

	e_core_gi <- expect_no_warning(tryCatch(
		simulateDataCore(
			N = 20,
			T = 5,
			G = 2,
			d = 1,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			beta = cf$beta,
			gen_ints = NA,
			seed = 1L
		),
		error = identity
	))
	expect_identical(
		msg_of(e_core_gi),
		"simulateDataCore(): `gen_ints` must be a single logical (TRUE or FALSE)."
	)
	expect_null(call_of(e_core_gi))
})

test_that("processCovs() and fetwfe() support balanced panels with empty-string unit ID '' (#672)", {
	set.seed(672)
	T_n <- 4L
	units <- c("", paste0("u", 2:10))
	N_n <- length(units)
	df <- data.frame(
		time = rep(seq_len(T_n), times = N_n),
		unit = rep(units, each = T_n),
		treatment = c(
			rep(0L, 4 * T_n),
			rep(c(0L, 1L, 1L, 1L), 3),
			rep(c(0L, 0L, 1L, 1L), 3)
		),
		cov1 = rep(rnorm(N_n), each = T_n),
		y = rnorm(N_n * T_n),
		stringsAsFactors = FALSE
	)

	res_pc <- fetwfe:::processCovs(
		df = df,
		units = units,
		unit_var = "unit",
		times = seq_len(T_n),
		time_var = "time",
		covs = "cov1",
		resp_var = "y",
		T = T_n,
		verbose = FALSE
	)
	expect_equal(nrow(res_pc$df), N_n * T_n)
	expect_equal(sum(res_pc$df$unit == ""), T_n)

	fit <- fetwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = "cov1",
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		verbose = FALSE
	)
	expect_s3_class(fit, "fetwfe")
	expect_equal(fit$N, N_n)

	# An actually unbalanced '' unit still triggers the balance error.
	df_unbal <- df[-1L, ]
	expect_error(
		fetwfe:::processCovs(
			df = df_unbal,
			units = units,
			unit_var = "unit",
			times = seq_len(T_n),
			time_var = "time",
			covs = "cov1",
			resp_var = "y",
			T = T_n,
			verbose = FALSE
		),
		"does not have exactly T = 4 observations",
		fixed = TRUE
	)
})

test_that(".build_jacobian() accepts never-treated share <= 1e-6 while rejecting sum >= 1 (#672)", {
	cpo <- c(0.5, 0.5 - 1e-7)
	j_ols <- expect_no_error(
		fetwfe:::.build_jacobian(cpo, G = 2L, mode = "scalar_block_avg")
	)
	expect_equal(dim(j_ols), c(2L, 2L))
	expect_true(all(is.finite(j_ols)))

	d_inv <- diag(3)
	j_fet <- expect_no_error(
		fetwfe:::.build_jacobian(
			cpo,
			G = 2L,
			d_inv_treat_sel = d_inv,
			mode = "scalar_block_avg",
			first_inds = c(1L, 3L),
			num_treats = 3L
		)
	)
	expect_equal(dim(j_fet), c(2L, 3L))
	expect_true(all(is.finite(j_fet)))

	expect_error(
		fetwfe:::.build_jacobian(
			c(0.5, 0.5),
			G = 2L,
			mode = "scalar_block_avg"
		),
		"sum(cohort_probs_overall) < 1 is not TRUE",
		fixed = TRUE
	)
})

test_that(".validate_fetwfe() and post-estimation accessors allow never-treated share <= 1e-6 (#672)", {
	cf <- genCoefs(G = 2, T = 4, d = 0, density = 1, eff_size = 1, seed = 672L)
	sim <- simulateData(
		cf,
		N = 30,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 672L
	)
	fit <- fetwfeWithSimulatedData(sim, q = 0.5, verbose = FALSE)
	fit$cohort_probs_overall <- c(0.5, 0.5 - 1e-7)

	expect_silent(fetwfe:::.validate_fetwfe(fit))
	expect_no_error(es <- eventStudy(fit))
	expect_true(all(is.finite(es$se)))
	expect_no_error(cta <- cohortTimeATTs(fit))
	expect_true(all(is.finite(cta$se)))
	expect_no_error(sci <- simultaneousCIs(fit, family = "cohort"))
	expect_true(all(is.finite(sci$ci$simultaneous_ci_low)))

	fit_bad <- fit
	fit_bad$cohort_probs_overall <- c(0.5, 0.5)
	expect_error(
		fetwfe:::.validate_fetwfe(fit_bad),
		"C5 sum(cohort_probs_overall) < 1",
		fixed = TRUE
	)
})

test_that("model-based scalar variance sites floor tiny negative rounding noise without NaN (#672)", {
	# .compute_att_var1() model-based branch
	psi_mat <- matrix(c(1, 0), nrow = 1L, ncol = 2L)
	v1 <- expect_no_warning(
		fetwfe:::.compute_att_var1(
			psi_mat = psi_mat,
			cohort_probs = c(0.5, 0.5),
			se_type = "default",
			sandwich_full = NULL,
			treat_block_mask = NULL,
			sig_eps_sq = 1,
			gram_inv = matrix(-1e-12, 1L, 1L),
			N = 10L,
			T = 5L,
			label = "test_site/att_var_1"
		)
	)
	expect_identical(v1, 0)

	# getCohortATTsFinal() model-based branch
	X_dummy <- matrix(0, nrow = 10L, ncol = 2L)
	res_catt <- testthat::with_mocked_bindings(
		fetwfe:::getCohortATTsFinal(
			N = 5L,
			T = 2L,
			G = 1L,
			num_treats = 1L,
			X_final = X_dummy,
			sig_eps_sq = 1,
			tes = 0.5,
			c_names = "2",
			first_inds = 1L,
			calc_ses = TRUE,
			sel_feat_inds = NA,
			sel_treat_inds_shifted = 1L,
			treat_inds = 1L,
			fused = FALSE,
			include_selected = FALSE,
			se_type = "default"
		),
		.recompute_gram_and_sandwich = function(...) {
			list(
				gram_inv = matrix(-1e-12, 1L, 1L),
				calc_ses = TRUE,
				sandwich_full = NULL,
				treat_block_mask = NULL
			)
		},
		.package = "fetwfe"
	)
	expect_identical(as.numeric(res_catt$cohort_te_ses), 0)

	# .event_study_core() and cohortTimeATTs() model-based branches
	cf <- genCoefs(G = 2, T = 4, d = 0, density = 1, eff_size = 1, seed = 672L)
	sim <- simulateData(
		cf,
		N = 30,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 672L
	)
	fit <- fetwfeWithSimulatedData(sim, q = 0.5, verbose = FALSE)
	es_neg <- testthat::with_mocked_bindings(
		eventStudy(fit),
		.recompute_gram_and_sandwich = function(...) {
			k <- length(which(fit$internal$theta_hat[fit$treat_inds + 1L] != 0))
			list(
				gram_inv = matrix(-1e-14, k, k),
				calc_ses = TRUE,
				sandwich_full = NULL,
				treat_block_mask = NULL
			)
		},
		.package = "fetwfe"
	)
	expect_true(all(is.finite(es_neg$se)))
	expect_true(all(es_neg$se >= 0))

	cta_neg <- testthat::with_mocked_bindings(
		cohortTimeATTs(fit),
		.recompute_gram_and_sandwich = function(...) {
			k <- length(which(fit$internal$theta_hat[fit$treat_inds + 1L] != 0))
			list(
				gram_inv = matrix(-1e-14, k, k),
				calc_ses = TRUE,
				sandwich_full = NULL,
				treat_block_mask = NULL
			)
		},
		.package = "fetwfe"
	)
	expect_true(all(is.finite(cta_neg$se)))
	expect_true(all(cta_neg$se >= 0))
})

test_that(".compute_cluster_robust_sandwich() and .recompute_gram_and_sandwich() honor on_singular = 'degrade' (#672)", {
	X_sing <- matrix(1, nrow = 8L, ncol = 2L)
	res_vec <- rnorm(8L)

	expect_warning(
		sw <- fetwfe:::.compute_cluster_robust_sandwich(
			X_S = X_sing,
			residuals = res_vec,
			N = 4L,
			T = 2L,
			on_singular = "degrade"
		),
		"not invertible",
		fixed = TRUE
	)
	expect_null(sw)

	expect_warning(
		asm <- fetwfe:::.assemble_cluster_robust_sandwich(
			X_final = X_sing,
			y_final = res_vec,
			N = 4L,
			T = 2L,
			treat_inds = 1L,
			on_singular = "degrade"
		),
		"not invertible",
		fixed = TRUE
	)
	expect_null(asm$sandwich_full)
	expect_null(asm$treat_block_mask)

	# Even if getGramInv() succeeded, a singular sandwich degrades when
	# on_singular = "degrade" and stops with stop_message when on_singular = "stop".
	testthat::with_mocked_bindings(
		expect_warning(
			gs_deg <- fetwfe:::.recompute_gram_and_sandwich(
				X_final = X_sing,
				y_final = res_vec,
				N = 4L,
				T = 2L,
				treat_inds = 1L,
				num_treats = 1L,
				sel_feat_inds = c(1L, 2L),
				sel_treat_inds_shifted = 1L,
				se_type = "cluster",
				on_singular = "degrade"
			),
			"not invertible",
			fixed = TRUE
		),
		getGramInv = function(...) {
			list(gram_inv = matrix(1, 1L, 1L), calc_ses = TRUE)
		},
		.package = "fetwfe"
	)
	expect_identical(gs_deg$calc_ses, FALSE)
	expect_true(is.na(gs_deg$gram_inv))
	expect_null(gs_deg$sandwich_full)
	expect_null(gs_deg$treat_block_mask)

	testthat::with_mocked_bindings(
		expect_warning(
			err_stop <- tryCatch(
				fetwfe:::.recompute_gram_and_sandwich(
					X_final = X_sing,
					y_final = res_vec,
					N = 4L,
					T = 2L,
					treat_inds = 1L,
					num_treats = 1L,
					sel_feat_inds = c(1L, 2L),
					sel_treat_inds_shifted = 1L,
					se_type = "cluster",
					on_singular = "stop",
					stop_message = fetwfe:::.SINGULAR_GRAM_ANALYTIC_STOP_MSG
				),
				error = identity
			),
			"not invertible",
			fixed = TRUE
		),
		getGramInv = function(...) {
			list(gram_inv = matrix(1, 1L, 1L), calc_ses = TRUE)
		},
		.package = "fetwfe"
	)
	expect_identical(
		msg_of(err_stop),
		fetwfe:::.SINGULAR_GRAM_ANALYTIC_STOP_MSG
	)
})

test_that("event-study and simultaneous-CI S_V guards handle non-finite cohort_probs_overall without crashing (#672)", {
	d_inv <- diag(3)
	expect_identical(
		fetwfe:::.event_study_var2(
			e = 0L,
			V_e = c(1L, 2L),
			theta_hat_treat_sel = c(1, 1, 1),
			d_inv_treat_sel = d_inv,
			cohort_probs_overall = c(NA_real_, 0.5),
			first_inds = c(1L, 3L),
			N = 20L,
			T = 3L,
			G = 2L
		),
		0
	)

	j_na <- fetwfe:::.build_jacobian(
		cohort_probs_overall = c(NA_real_, 0.5),
		G = 2L,
		d_inv_treat_sel = d_inv,
		mode = "per_effect_masked",
		V_e = c(1L, 2L),
		first_inds = c(1L, 3L),
		e = 0L
	)
	expect_equal(j_na, matrix(0, nrow = 2L, ncol = 3L))

	psi_na <- fetwfe:::.build_psi_tes_for_family(
		family = "event_study",
		G = 2L,
		T = 3L,
		num_treats = 3L,
		first_inds = c(1L, 3L),
		cohort_offsets_int = c(2L, 3L),
		cohort_probs_overall = c(NA_real_, 0.5),
		contrasts = NULL
	)
	expect_true(all(psi_na == 0))

	cf <- genCoefs(G = 2, T = 4, d = 0, density = 1, eff_size = 1, seed = 672L)
	sim <- simulateData(
		cf,
		N = 30,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 672L
	)
	fit <- fetwfeWithSimulatedData(sim, q = 0.5, verbose = FALSE)
	fit$cohort_probs_overall <- c(NA_real_, fit$cohort_probs_overall[2L])
	es_na <- testthat::with_mocked_bindings(
		expect_no_error(fetwfe:::.event_study_core(fit, ci_type = "pointwise")),
		.check_for_event_study = function(x) {
			list(has_valid_ses = isTRUE(x$calc_ses))
		},
		.package = "fetwfe"
	)
	expect_true(all(is.na(es_na$se[1:2])))
})
