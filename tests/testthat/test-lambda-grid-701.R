# Regression and unit tests for noise-anchored penalty-grid defaults,
# CV grid arguments, n > p boundary warnings (#701), and unified lambda.min /
# nlambda input validation (#491).

.lg701_sim <- function(trend = 0, seed = 17L) {
	coefs <- genCoefs(
		G = 3L,
		T = 5L,
		d = 1L,
		density = 0.5,
		eff_size = 2,
		seed = seed
	)
	sim <- simulateData(
		coefs,
		N = 90L,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = seed
	)
	if (trend != 0) {
		y <- sim$response
		sim$pdata[[y]] <- sim$pdata[[y]] + trend * sim$pdata[[sim$time_var]]
	}
	w <- sim$indep_counts[-1L] / sum(sim$indep_counts[-1L])
	true_att <- sum(w * getTes(coefs)$actual_cohort_tes)
	list(sim = sim, coefs = coefs, true_att = true_att)
}

test_that(".bridge_lambda_max matches grpreg:::setupLambda.gBridge and filters constant/near-constant columns (#701)", {
	set.seed(7010L)
	n <- 80L
	p <- 10L
	X <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
	y <- 3 * X[, 1L] - 1.5 * X[, 2L] + stats::rnorm(n)

	for (qval in c(0.5, 0.25)) {
		g_fit <- grpreg::gBridge(
			X = X,
			y = y,
			gamma = qval,
			nlambda = 5L,
			eps = 1e-5,
			max.iter = 1000000L
		)
		lmax_ours <- fetwfe:::.bridge_lambda_max(X = X, y = y, gamma = qval)
		expect_equal(lmax_ours, max(g_fit$lambda), tolerance = 1e-10)
	}

	# Constant column, centering-dust constant column, and sub-1e-6 SD column are ignored.
	X_const <- cbind(X, rep(5, n), rep(0.7, n), seq_len(n) * 1e-9)
	expect_equal(
		fetwfe:::.bridge_lambda_max(X_const, y, gamma = 0.5),
		fetwfe:::.bridge_lambda_max(X, y, gamma = 0.5),
		tolerance = 1e-12
	)
	expect_identical(
		fetwfe:::.bridge_lambda_max(matrix(0.7, nrow = n, ncol = 3L), y, 0.5),
		0
	)
})

test_that(".prepare_lasso_lambda_grid handles auto/explicit bounds, lambda_min_ratio precedence, high_dim, and null problems (#701)", {
	set.seed(7011L)
	X_lo <- matrix(stats::rnorm(60L * 5L), nrow = 60L, ncol = 5L)
	y_lo <- 2 * X_lo[, 1L] + stats::rnorm(60L)

	# Default low-dim ratio = 1e-4, nlambda = 100L.
	g_def <- fetwfe:::.prepare_lasso_lambda_grid(X_lo, y_lo)
	expect_false(g_def$is_null)
	expect_length(g_def$lam_grid, 100L)
	expect_equal(
		min(g_def$lam_grid) / max(g_def$lam_grid),
		1e-4,
		tolerance = 1e-10
	)

	# lambda_min_ratio takes precedence over lambda.min.
	g_prec <- fetwfe:::.prepare_lasso_lambda_grid(
		X_lo,
		y_lo,
		lambda.max = 4,
		lambda.min = 0.2,
		lambda_min_ratio = 0.05,
		nlambda = 12L
	)
	expect_length(g_prec$lam_grid, 12L)
	expect_equal(max(g_prec$lam_grid), 4, tolerance = 1e-12)
	expect_equal(min(g_prec$lam_grid), 4 * 0.05, tolerance = 1e-12)

	# nlambda = 1L evaluates lmax alone.
	g_one <- fetwfe:::.prepare_lasso_lambda_grid(
		X_lo,
		y_lo,
		lambda.max = 3,
		lambda.min = 0.1,
		nlambda = 1L
	)
	expect_equal(g_one$lam_grid, 3, tolerance = 1e-12)

	# High-dim default ratio = 0.01.
	X_hi <- matrix(stats::rnorm(10L * 15L), nrow = 10L, ncol = 15L)
	y_hi <- stats::rnorm(10L)
	g_hi <- fetwfe:::.prepare_lasso_lambda_grid(X_hi, y_hi, nlambda = 20L)
	expect_equal(
		min(g_hi$lam_grid) / max(g_hi$lam_grid),
		0.01,
		tolerance = 1e-10
	)

	# Null problem (constant y): auto lmax = 1, explicit lambda.max respected.
	g_null_auto <- fetwfe:::.prepare_lasso_lambda_grid(
		X_lo,
		rep(2, 60L),
		nlambda = 10L
	)
	expect_true(g_null_auto$is_null)
	expect_equal(max(g_null_auto$lam_grid), 1, tolerance = 1e-12)

	g_null_exp <- fetwfe:::.prepare_lasso_lambda_grid(
		X_lo,
		rep(2, 60L),
		lambda.max = 5,
		lambda.min = 0.1,
		nlambda = 10L
	)
	expect_true(g_null_exp$is_null)
	expect_equal(max(g_null_exp$lam_grid), 5, tolerance = 1e-12)
	expect_equal(min(g_null_exp$lam_grid), 0.5, tolerance = 1e-12)
})

test_that(".resolve_lambda_grid_defaults covers n > p, n <= p, gls = TRUE/FALSE, explicit overrides, floor, and 200L cap (#701)", {
	set.seed(7012L)
	n <- 100L
	p <- 10L
	X <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
	y_strong <- 100 * X[, 1L] + stats::rnorm(n)
	y_huge <- 1e9 * X[, 1L] + stats::rnorm(n)

	# High-dim (n <= p) keeps baseline ratio and nlambda = 100L even under huge signal.
	X_hd <- matrix(stats::rnorm(10L * 15L), nrow = 10L, ncol = 15L)
	y_hd <- 1e6 * X_hd[, 1L] + stats::rnorm(10L)
	hd_q05 <- fetwfe:::.resolve_lambda_grid_defaults(
		X_hd,
		y_hd,
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expect_identical(hd_q05$lambda.min, 0.05)
	expect_identical(hd_q05$nlambda, 100L)

	hd_q1 <- fetwfe:::.resolve_lambda_grid_defaults(
		X_hd,
		y_hd,
		q = 1,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expect_identical(hd_q1$lambda.min, 0.01)
	expect_identical(hd_q1$nlambda, 100L)

	# Explicit lambda.min or explicit lambda.max disables noise-anchoring.
	exp_lmin <- fetwfe:::.resolve_lambda_grid_defaults(
		X,
		y_strong,
		q = 0.5,
		lambda.max = NA,
		lambda.min = 0.02,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expect_identical(exp_lmin$lambda.min, 0.02)
	expect_identical(exp_lmin$nlambda, 100L)

	exp_lmax <- fetwfe:::.resolve_lambda_grid_defaults(
		X,
		y_strong,
		q = 0.5,
		lambda.max = 2,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expect_identical(exp_lmax$lambda.min, 1e-3)
	expect_identical(exp_lmax$nlambda, 100L)

	# Explicit non-100 nlambda widens ratio but preserves user nlambda verbatim.
	exp_nl <- fetwfe:::.resolve_lambda_grid_defaults(
		X,
		y_strong,
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 50L,
		sig_eps_sq = 1
	)
	expect_lt(exp_nl$lambda.min, 1e-3)
	expect_identical(exp_nl$nlambda, 50L)

	# Binding 1e-8 ratio floor and binding 200L auto-nlambda cap for both q < 1 and q = 1.
	for (qval in c(0.5, 1)) {
		clamped <- fetwfe:::.resolve_lambda_grid_defaults(
			X,
			y_huge,
			q = qval,
			lambda.max = NA,
			lambda.min = NA,
			nlambda = 100L,
			sig_eps_sq = 1
		)
		expect_equal(clamped$lambda.min, 1e-8, tolerance = 1e-15)
		expect_identical(clamped$nlambda, 200L)
	}

	# gls = FALSE (sig_eps_sq = NA) uses OLS residual SD and is scale-invariant.
	gls_f1 <- fetwfe:::.resolve_lambda_grid_defaults(
		X,
		y_strong,
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = NA
	)
	gls_f1000 <- fetwfe:::.resolve_lambda_grid_defaults(
		X,
		1000 * y_strong,
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = NA
	)
	expect_lt(gls_f1$lambda.min, 1e-3)
	expect_identical(gls_f1$nlambda, 166L)
	expect_equal(gls_f1000$lambda.min, gls_f1$lambda.min, tolerance = 1e-10)
	expect_identical(gls_f1000$nlambda, gls_f1$nlambda)

	# gls = FALSE edge cases: df_ols == 0 (n = p + 1), collinear X, and noiseless y = X b.
	X_np1 <- matrix(stats::rnorm(11L * 10L), nrow = 11L, ncol = 10L)
	y_np1 <- 100 * X_np1[, 1L] + stats::rnorm(11L)
	res_np1 <- fetwfe:::.resolve_lambda_grid_defaults(
		X_np1,
		y_np1,
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = NA
	)
	expect_identical(res_np1$lambda.min, 1e-3)
	expect_identical(res_np1$nlambda, 100L)

	X_col <- cbind(X[, 1:5], X[, 1:5])
	res_col <- fetwfe:::.resolve_lambda_grid_defaults(
		X_col,
		y_strong,
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = NA
	)
	expect_lt(res_col$lambda.min, 1e-3)
	expect_gt(res_col$nlambda, 100L)

	y_exact <- 5 * X[, 1L] - 2 * X[, 2L]
	res_exact <- fetwfe:::.resolve_lambda_grid_defaults(
		X,
		y_exact,
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = NA
	)
	expect_identical(res_exact$lambda.min, 1e-3)
	expect_identical(res_exact$nlambda, 100L)
})

test_that("strong common trends recover accurate ATT across fetwfe/betwfe, CV/BIC, q = 0.5/1, and gls = FALSE (#701)", {
	skip_on_cran()
	d20 <- .lg701_sim(trend = 20)
	for (fn in list(fetwfeWithSimulatedData, betwfeWithSimulatedData)) {
		for (sel in c("cv", "bic")) {
			fit <- expect_no_warning(fn(d20$sim, lambda_selection = sel))
			expect_lt(abs(fit$att_hat - d20$true_att), 2 * fit$att_se)
			expect_gt(fit$lambda_star, fit$lambda.min)
			expect_lt(fit$lambda.min / fit$lambda.max, 1e-3)
		}
	}

	d80 <- .lg701_sim(trend = 80)
	for (sel in c("cv", "bic")) {
		fit_fe <- expect_no_warning(
			fetwfeWithSimulatedData(d80$sim, lambda_selection = sel)
		)
		expect_lt(abs(fit_fe$att_hat - d80$true_att), 2 * fit_fe$att_se)
		expect_gt(fit_fe$lambda_star, fit_fe$lambda.min)
	}
	fit_be80_cv <- expect_no_warning(
		betwfeWithSimulatedData(d80$sim, lambda_selection = "cv")
	)
	expect_lt(abs(fit_be80_cv$att_hat - d80$true_att), 2 * fit_be80_cv$att_se)
	expect_gt(fit_be80_cv$lambda_star, fit_be80_cv$lambda.min)

	fit_be80_bic <- expect_no_warning(
		betwfeWithSimulatedData(d80$sim, lambda_selection = "bic")
	)
	expect_lt(abs(fit_be80_bic$att_hat - d80$true_att), 2 * fit_be80_bic$att_se)
	expect_gt(fit_be80_bic$lambda_star, fit_be80_bic$lambda.min)

	# q = 1 at trend = 200
	d200 <- .lg701_sim(trend = 200)
	for (sel in c("cv", "bic")) {
		fit_q1_fe <- expect_no_warning(
			fetwfeWithSimulatedData(d200$sim, q = 1, lambda_selection = sel)
		)
		expect_lt(abs(fit_q1_fe$att_hat - d200$true_att), 0.5)
		expect_gt(fit_q1_fe$lambda_star, fit_q1_fe$lambda.min)
		expect_lt(fit_q1_fe$lambda.min / fit_q1_fe$lambda.max, 1e-4)
	}
	fit_q1_be_bic <- expect_no_warning(
		betwfeWithSimulatedData(d200$sim, q = 1, lambda_selection = "bic")
	)
	expect_lt(abs(fit_q1_be_bic$att_hat - d200$true_att), 0.75)
	expect_gt(fit_q1_be_bic$lambda_star, fit_q1_be_bic$lambda.min)
	expect_lt(fit_q1_be_bic$lambda.min / fit_q1_be_bic$lambda.max, 1e-4)

	fit_q1_be_cv <- NULL
	expect_warning(
		fit_q1_be_cv <- betwfeWithSimulatedData(
			d200$sim,
			q = 1,
			lambda_selection = "cv"
		),
		"If the grid appears too narrow, consider refitting with a smaller lambda.min ratio and larger nlambda.",
		fixed = TRUE
	)
	expect_lt(abs(fit_q1_be_cv$att_hat - d200$true_att), 0.5)

	# gls = FALSE (n > p) at trend = 20 recovers ATT and preserves ratio under y -> 100 * y
	fit_ols_cv <- NULL
	expect_warning(
		fit_ols_cv <- fetwfe(
			pdata = d20$sim$pdata,
			time_var = d20$sim$time_var,
			unit_var = d20$sim$unit_var,
			treatment = d20$sim$treatment,
			covs = d20$sim$covs,
			response = d20$sim$response,
			indep_counts = d20$sim$indep_counts,
			gls = FALSE,
			lambda_selection = "cv"
		),
		"If the grid appears too narrow, consider refitting with a smaller lambda.min ratio and larger nlambda.",
		fixed = TRUE
	)
	expect_lt(abs(fit_ols_cv$att_hat - d20$true_att), 0.5)
	expect_lt(fit_ols_cv$lambda.min / fit_ols_cv$lambda.max, 1e-3)

	fit_ols_bic <- expect_no_warning(fetwfe(
		pdata = d20$sim$pdata,
		time_var = d20$sim$time_var,
		unit_var = d20$sim$unit_var,
		treatment = d20$sim$treatment,
		covs = d20$sim$covs,
		response = d20$sim$response,
		indep_counts = d20$sim$indep_counts,
		gls = FALSE,
		lambda_selection = "bic"
	))
	expect_lt(abs(fit_ols_bic$att_hat - d20$true_att), 0.5)
	expect_gt(fit_ols_bic$lambda_star, fit_ols_bic$lambda.min)
	expect_lt(fit_ols_bic$lambda.min / fit_ols_bic$lambda.max, 1e-3)

	pd_scaled <- d20$sim$pdata
	pd_scaled[[d20$sim$response]] <- 100 * pd_scaled[[d20$sim$response]]
	fit_ols_1 <- fetwfe(
		pdata = d20$sim$pdata,
		time_var = d20$sim$time_var,
		unit_var = d20$sim$unit_var,
		treatment = d20$sim$treatment,
		covs = d20$sim$covs,
		response = d20$sim$response,
		gls = FALSE,
		lambda_selection = "bic"
	)
	fit_ols_100 <- fetwfe(
		pdata = pd_scaled,
		time_var = d20$sim$time_var,
		unit_var = d20$sim$unit_var,
		treatment = d20$sim$treatment,
		covs = d20$sim$covs,
		response = d20$sim$response,
		gls = FALSE,
		lambda_selection = "bic"
	)
	expect_equal(
		fit_ols_100$lambda.min / fit_ols_100$lambda.max,
		fit_ols_1$lambda.min / fit_ols_1$lambda.max,
		tolerance = 1e-8
	)
})

test_that("CV honors lambda.max, lambda.min (including 0), and nlambda (including 1L, 2L, 25L) across all axes (#701)", {
	d0 <- .lg701_sim(trend = 0)
	sim <- d0$sim

	# Custom lambda.max, lambda.min, nlambda = 25L across fetwfe/betwfe x q=0.5/1 x add_ridge=FALSE/TRUE
	for (fn in list(fetwfeWithSimulatedData, betwfeWithSimulatedData)) {
		for (qval in c(0.5, 1)) {
			for (ridge in c(FALSE, TRUE)) {
				fit <- suppressWarnings(fn(
					sim,
					q = qval,
					lambda_selection = "cv",
					lambda.max = 4,
					lambda.min = 0.002,
					nlambda = 25L,
					cv_folds = 3L,
					add_ridge = ridge
				))
				expect_equal(fit$lambda.max, 4, tolerance = 1e-10)
				expect_equal(fit$lambda.min, 4 * 0.002, tolerance = 1e-10)
			}
		}
	}

	# lambda.min = 0 (with nlambda = 15L) and nlambda = 1L (with lambda.min = NA and 0.1) on CV
	for (qval in c(0.5, 1)) {
		for (ridge in c(FALSE, TRUE)) {
			f_zero <- expect_no_warning(fetwfeWithSimulatedData(
				sim,
				q = qval,
				lambda_selection = "cv",
				lambda.min = 0,
				nlambda = 15L,
				cv_folds = 3L,
				add_ridge = ridge
			))
			expect_equal(f_zero$lambda.min, 0, tolerance = 1e-12)

			for (lmin_val in c(NA_real_, 0.1)) {
				f_one <- expect_no_warning(fetwfeWithSimulatedData(
					sim,
					q = qval,
					lambda_selection = "cv",
					lambda.min = lmin_val,
					nlambda = 1L,
					cv_folds = 3L,
					add_ridge = ridge
				))
				expect_equal(
					f_one$lambda.min,
					f_one$lambda.max,
					tolerance = 1e-12
				)
			}
		}
	}

	# nlambda = 2L on CV with explicit lambda.max and lambda.min
	f_two <- suppressWarnings(fetwfeWithSimulatedData(
		sim,
		q = 1,
		lambda_selection = "cv",
		lambda.max = 2,
		lambda.min = 0.1,
		nlambda = 2L,
		cv_folds = 3L
	))
	expect_equal(f_two$lambda.max, 2, tolerance = 1e-12)
	expect_equal(f_two$lambda.min, 0.2, tolerance = 1e-12)
})

test_that("CV truncation warnings honor non-100 nlambda thresholds and wording (#701)", {
	d0 <- .lg701_sim(trend = 0)
	fit_ref <- fetwfeWithSimulatedData(d0$sim, lambda_selection = "bic")
	X_s <- fetwfe:::my_scale(fit_ref$internal$X_final)
	y_s <- fit_ref$internal$y_final

	# Un-truncated non-100 nlambda = 25L emits zero warnings and produces length-25 paths
	# on both unaugmented (auto and explicit lambda.max) and augmented CV.
	cv_g25 <- expect_no_warning(fetwfe:::.cv_grpreg_label_free(
		X = X_s,
		y = y_s,
		N = fit_ref$N,
		T = fit_ref$T,
		gamma = 0.5,
		cv_folds = 3L,
		cv_seed = 1L,
		nlambda = 25L
	))
	expect_length(cv_g25$lambda, 25L)

	cv_g25_lmax <- expect_no_warning(fetwfe:::.cv_grpreg_label_free(
		X = X_s,
		y = y_s,
		N = fit_ref$N,
		T = fit_ref$T,
		gamma = 0.5,
		cv_folds = 3L,
		cv_seed = 1L,
		lambda.max = 4,
		nlambda = 25L
	))
	expect_length(cv_g25_lmax$lambda, 25L)

	X_ridge <- diag(1e-4, ncol(X_s))
	cv_a25 <- expect_no_warning(fetwfe:::.cv_augmented_label_free(
		X_real = X_s,
		y_real = y_s,
		X_ridge = X_ridge,
		N = fit_ref$N,
		T = fit_ref$T,
		gamma = 0.5,
		cv_folds = 3L,
		cv_seed = 1L,
		nlambda = 25L
	))
	expect_length(cv_a25$lambda, 25L)

	# Unaugmented CV truncated under nlambda = 50L names "of 50 penalties".
	testthat::with_mocked_bindings(
		.BRIDGE_MAX_ITER = 600L,
		.package = "fetwfe",
		{
			w_trunc <- NULL
			withCallingHandlers(
				fetwfe:::.cv_grpreg_label_free(
					X = X_s,
					y = y_s,
					N = fit_ref$N,
					T = fit_ref$T,
					gamma = 0.5,
					cv_folds = 3L,
					cv_seed = 1L,
					nlambda = 50L
				),
				warning = function(cnd) {
					w_trunc <<- conditionMessage(cnd)
					invokeRestart("muffleWarning")
				}
			)
			expect_match(
				w_trunc,
				"of 50 penalties after reaching the iteration limit (600)",
				fixed = TRUE
			)
			expect_match(
				w_trunc,
				"subtracting a fixed reference value before fitting can improve convergence",
				fixed = TRUE
			)
		}
	)

	# Augmented CV with nlambda = 150L truncated to 120L (> 100L) still warns
	# and names "120 of 150 penalties".
	testthat::with_mocked_bindings(
		.fit_augmented_path_centered = function(
			X_real,
			y_real,
			X_ridge,
			q,
			lam_real,
			warn = TRUE
		) {
			k <- min(length(lam_real), 120L)
			list(
				beta = matrix(0, nrow = ncol(X_real) + 1L, ncol = k),
				lambda = lam_real[seq_len(k)]
			)
		},
		.package = "fetwfe",
		{
			expect_warning(
				fetwfe:::.cv_augmented_label_free(
					X_real = X_s,
					y_real = y_s,
					X_ridge = X_ridge,
					N = fit_ref$N,
					T = fit_ref$T,
					gamma = 0.5,
					cv_folds = 3L,
					cv_seed = 1L,
					nlambda = 150L
				),
				"120 of 150 penalties after reaching the iteration limit",
				fixed = TRUE
			)
		}
	)
})

test_that("n > p boundary warning fires on narrow grids, escalates under warn = 2, and stays silent on p >= NT (#701)", {
	d0 <- .lg701_sim(trend = 0)
	sim <- d0$sim

	for (fn in list(fetwfeWithSimulatedData, betwfeWithSimulatedData)) {
		for (sel in c("cv", "bic")) {
			for (qval in c(0.5, 1)) {
				fit_bnd <- NULL
				expect_warning(
					fit_bnd <- fn(
						sim,
						q = qval,
						lambda_selection = sel,
						lambda.min = 0.5,
						nlambda = 5L,
						cv_folds = 3L
					),
					"Selected lambda_star equals the smallest penalty on the grid",
					fixed = TRUE
				)
				expect_true(is.numeric(fit_bnd$lambda_star))
			}
		}
	}

	# Warning formats both lambda.min and ratio, advises a smaller ratio and larger
	# nlambda, stays silent when lambda_star == 0 == lambda.min, and escalates under warn = 2.
	w_msg <- NULL
	withCallingHandlers(
		fetwfeWithSimulatedData(
			sim,
			lambda_selection = "bic",
			lambda.max = 4,
			lambda.min = 0.5,
			nlambda = 5L
		),
		warning = function(cnd) {
			w_msg <<- conditionMessage(cnd)
			invokeRestart("muffleWarning")
		}
	)
	expect_match(w_msg, "lambda_star", fixed = TRUE)
	expect_match(w_msg, "(smallest penalty = 2, ratio = 0.5)", fixed = TRUE)
	expect_match(
		w_msg,
		"Treatment-effect estimates may be over-shrunk; consider refitting with a smaller lambda.min ratio and larger nlambda.",
		fixed = TRUE
	)

	# User-supplied lambda.min alone (lambda.max = NA) also emits the over-shrunk wording.
	expect_warning(
		fetwfeWithSimulatedData(
			sim,
			lambda_selection = "bic",
			lambda.min = 0.5,
			nlambda = 5L
		),
		"Treatment-effect estimates may be over-shrunk",
		fixed = TRUE
	)

	fit_zero_hit <- expect_no_warning(fetwfeWithSimulatedData(
		sim,
		lambda_selection = "bic",
		lambda.max = 1e6,
		lambda.min = 0,
		nlambda = 2L
	))
	expect_equal(fit_zero_hit$lambda_star, 0, tolerance = 1e-12)

	old_warn <- options(warn = 2)
	on.exit(options(old_warn), add = TRUE)
	expect_error(
		fetwfeWithSimulatedData(
			sim,
			lambda_selection = "bic",
			lambda.min = 0.5,
			nlambda = 5L
		),
		"Selected lambda_star equals the smallest penalty on the grid",
		fixed = TRUE
	)
	options(old_warn)

	# High-dimensional (p >= NT) fits stay silent even on a narrow grid where lambda_star == lambda.min,
	# and keep default ratios 0.05 (q < 1) / 0.01 (q = 1).
	coefs_hd <- genCoefs(
		G = 4L,
		T = 6L,
		d = 3L,
		density = 0.2,
		eff_size = 2,
		seed = 7015L
	)
	sim_hd <- simulateData(
		coefs_hd,
		N = 15L,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 7015L,
		guarantee_rank_condition = FALSE
	)
	for (qval in c(0.5, 1)) {
		fit_hd_def <- expect_no_warning(fetwfeWithSimulatedData(
			sim_hd,
			q = qval,
			gls = FALSE,
			lambda_selection = "bic"
		))
		expect_gte(fit_hd_def$p, fit_hd_def$N * fit_hd_def$T)
		expect_equal(
			fit_hd_def$lambda.min / fit_hd_def$lambda.max,
			if (qval == 1) 0.01 else 0.05,
			tolerance = 1e-10
		)
		expect_no_warning(fetwfeWithSimulatedData(
			sim_hd,
			q = qval,
			gls = FALSE,
			lambda_selection = "bic",
			lambda.min = 0.5,
			nlambda = 5L
		))
	}

	# .fit_q1_nuisance() keeps its fixed 0.05 cap and emits no warning.
	fit_hd_gls <- expect_no_warning(fetwfeWithSimulatedData(
		sim_hd,
		q = 0.5,
		gls = FALSE,
		lambda_selection = "bic"
	))
	expect_no_warning(fetwfe:::.fit_q1_nuisance(
		X_final = fit_hd_gls$internal$X_final,
		y_final = fit_hd_gls$internal$y_final,
		N = fit_hd_gls$N,
		T = fit_hd_gls$T,
		cv_folds = 3L
	))
})

test_that("response-scale equivariance holds on strong-trend panels and divorce keeps 0.001/100 defaults (#701)", {
	skip_on_cran()
	d20 <- .lg701_sim(trend = 20)
	sim1 <- d20$sim
	sim100 <- sim1
	sim100$pdata[[sim100$response]] <- 100 * sim100$pdata[[sim100$response]]
	sim100$sig_eps_sq <- 100^2 * sim1$sig_eps_sq
	sim100$sig_eps_c_sq <- 100^2 * sim1$sig_eps_c_sq

	f1 <- expect_no_warning(fetwfeWithSimulatedData(sim1))
	f100 <- expect_no_warning(fetwfeWithSimulatedData(sim100))
	expect_equal(f100$att_hat / 100, f1$att_hat, tolerance = 1e-6)
	expect_equal(
		f100$lambda.min / f100$lambda.max,
		f1$lambda.min / f1$lambda.max,
		tolerance = 1e-8
	)

	skip_if_not_installed("bacondecomp")
	skip_if_not_installed("lme4")
	data("divorce", package = "bacondecomp", envir = environment())
	div <- divorce[divorce$sex == 2, ]
	# Fast single-path BIC check confirms divorce stays at ratio = 0.001, nlambda = 100L.
	div_warns <- character()
	div_fit <- withCallingHandlers(
		fetwfe(
			pdata = div,
			time_var = "year",
			unit_var = "st",
			treatment = "changed",
			covs = c("murderrate", "lnpersinc", "afdcrolls"),
			response = "suiciderate_elast_jag",
			q = 0.5,
			lambda_selection = "bic"
		),
		warning = function(w) {
			div_warns <<- c(div_warns, conditionMessage(w))
			invokeRestart("muffleWarning")
		}
	)
	expect_equal(
		div_fit$lambda.min / div_fit$lambda.max,
		1e-3,
		tolerance = 1e-10
	)
	expect_false(any(grepl(
		"Selected lambda_star equals the smallest penalty",
		div_warns,
		fixed = TRUE
	)))
})

test_that("checkFetwfeInputs unifies lambda.min in [0, 1), finite lambda.max, nlambda, and nlambda = 1 & lambda.min = 0 (#491, #701)", {
	d0 <- .lg701_sim(trend = 0)
	sim <- d0$sim

	# Valid lambda.max <= lambda.min < 1 works on both CV and BIC and both q = 0.5 and q = 1.
	for (qval in c(0.5, 1)) {
		for (sel in c("cv", "bic")) {
			fit <- suppressWarnings(fetwfeWithSimulatedData(
				sim,
				q = qval,
				lambda_selection = sel,
				lambda.max = 0.5,
				lambda.min = 0.6,
				nlambda = 10L,
				cv_folds = 3L
			))
			expect_equal(fit$lambda.max, 0.5, tolerance = 1e-10)
			expect_equal(fit$lambda.min, 0.3, tolerance = 1e-10)
		}
	}

	# Invalid lambda.min across q = 0.5 and q = 1, CV and BIC.
	for (qval in c(0.5, 1)) {
		for (sel in c("cv", "bic")) {
			for (bad in c(1, 1.5, Inf)) {
				expect_error(
					fetwfeWithSimulatedData(
						sim,
						q = qval,
						lambda_selection = sel,
						lambda.min = bad
					),
					paste0(
						"lambda.min is the ratio of the smallest to largest penalty and must be in [0, 1); got ",
						format(bad)
					),
					fixed = TRUE
				)
			}
			for (bad_neg in c(-0.1, -Inf)) {
				expect_error(
					fetwfeWithSimulatedData(
						sim,
						q = qval,
						lambda_selection = sel,
						lambda.min = bad_neg
					),
					paste0("lambda.min must be >= 0; got ", format(bad_neg)),
					fixed = TRUE
				)
			}
		}
	}

	# NULL, length-0, non-numeric, NaN, and multi-element all-NA rejected for lambda.max / lambda.min
	# without base-R warnings or coercion crashes.
	bad_lmax_cases <- list(
		list(
			val = NULL,
			msg = "lambda.max must be numeric or integer; got NULL"
		),
		list(
			val = numeric(0),
			msg = "lambda.max must be a single value; got length 0"
		),
		list(
			val = c(NA, NA),
			msg = "lambda.max must be numeric or integer; got logical"
		),
		list(
			val = c(NA_real_, NA_real_),
			msg = "lambda.max must be a single value; got length 2"
		),
		list(
			val = c(0.1, 0.2),
			msg = "lambda.max must be a single value; got length 2"
		),
		list(
			val = "0.1",
			msg = "lambda.max must be numeric or integer; got character"
		),
		list(
			val = NA_character_,
			msg = "lambda.max must be numeric or integer; got character"
		),
		list(
			val = NA_complex_,
			msg = "lambda.max must be numeric or integer; got complex"
		),
		list(
			val = factor(NA),
			msg = "lambda.max must be numeric or integer; got factor"
		),
		list(
			val = list(NA),
			msg = "lambda.max must be numeric or integer; got list"
		),
		list(
			val = data.frame(a = NA),
			msg = "lambda.max must be numeric or integer; got data.frame"
		),
		list(
			val = data.frame(a = c(NA, NA)),
			msg = "lambda.max must be numeric or integer; got data.frame"
		),
		list(
			val = function() 1,
			msg = "lambda.max must be numeric or integer; got function"
		),
		list(val = NaN, msg = "lambda.max must be finite; got NaN")
	)
	for (case in bad_lmax_cases) {
		expect_no_warning(expect_error(
			fetwfeWithSimulatedData(sim, lambda.max = case$val),
			case$msg,
			fixed = TRUE
		))
	}

	bad_lmin_cases <- list(
		list(
			val = NULL,
			msg = "lambda.min must be numeric or integer; got NULL"
		),
		list(
			val = numeric(0),
			msg = "lambda.min must be a single value; got length 0"
		),
		list(
			val = c(NA, NA),
			msg = "lambda.min must be numeric or integer; got logical"
		),
		list(
			val = c(NA_real_, NA_real_),
			msg = "lambda.min must be a single value; got length 2"
		),
		list(
			val = c(0.1, 0.2),
			msg = "lambda.min must be a single value; got length 2"
		),
		list(
			val = "0.1",
			msg = "lambda.min must be numeric or integer; got character"
		),
		list(
			val = NA_character_,
			msg = "lambda.min must be numeric or integer; got character"
		),
		list(
			val = NA_complex_,
			msg = "lambda.min must be numeric or integer; got complex"
		),
		list(
			val = factor(NA),
			msg = "lambda.min must be numeric or integer; got factor"
		),
		list(
			val = list(NA),
			msg = "lambda.min must be numeric or integer; got list"
		),
		list(
			val = data.frame(a = NA),
			msg = "lambda.min must be numeric or integer; got data.frame"
		),
		list(
			val = data.frame(a = c(NA, NA)),
			msg = "lambda.min must be numeric or integer; got data.frame"
		),
		list(
			val = function() 1,
			msg = "lambda.min must be numeric or integer; got function"
		),
		list(
			val = NaN,
			msg = "lambda.min is the ratio of the smallest to largest penalty and must be in [0, 1); got NaN"
		)
	)
	for (case in bad_lmin_cases) {
		expect_no_warning(expect_error(
			fetwfeWithSimulatedData(sim, lambda.min = case$val),
			case$msg,
			fixed = TRUE
		))
	}

	# lambda.max = Inf vs lambda.max <= 0 distinct messages.
	expect_error(
		fetwfeWithSimulatedData(sim, lambda.max = Inf),
		"lambda.max must be finite; got Inf",
		fixed = TRUE
	)
	expect_error(
		fetwfeWithSimulatedData(sim, lambda.max = -1),
		"lambda.max must be > 0; got -1",
		fixed = TRUE
	)

	# Invalid nlambda cases, including exact class/length/non-finite formatting and violation accumulation.
	expect_error(
		fetwfeWithSimulatedData(sim, nlambda = 0),
		"nlambda must be an integer >= 1; got 0",
		fixed = TRUE
	)
	expect_error(
		fetwfeWithSimulatedData(sim, nlambda = -5),
		"nlambda must be an integer >= 1; got -5",
		fixed = TRUE
	)
	expect_error(
		fetwfeWithSimulatedData(sim, nlambda = 1.5),
		"nlambda must be an integer >= 1; got 1.5",
		fixed = TRUE
	)
	expect_error(
		fetwfeWithSimulatedData(sim, nlambda = 2147483647.5),
		"nlambda must be an integer >= 1; got 2147483647.5",
		fixed = TRUE
	)
	expect_error(
		fetwfeWithSimulatedData(sim, nlambda = 2147483648),
		"nlambda must be within +/- .Machine$integer.max",
		fixed = TRUE
	)
	bad_nl_cases <- list(
		list(
			val = NA,
			msg = "nlambda must be a single integer; got logical (length 1)"
		),
		list(
			val = NA_integer_,
			msg = "nlambda must be an integer >= 1; got NA"
		),
		list(val = NaN, msg = "nlambda must be an integer >= 1; got NaN"),
		list(val = Inf, msg = "nlambda must be an integer >= 1; got Inf"),
		list(val = -Inf, msg = "nlambda must be an integer >= 1; got -Inf"),
		list(
			val = "10",
			msg = "nlambda must be a single integer; got character (length 1)"
		),
		list(
			val = NULL,
			msg = "nlambda must be a single integer; got NULL (length 0)"
		),
		list(
			val = c(10L, 20L),
			msg = "nlambda must be a single integer; got integer (length 2)"
		)
	)
	for (case in bad_nl_cases) {
		expect_error(
			fetwfeWithSimulatedData(sim, nlambda = case$val),
			case$msg,
			fixed = TRUE
		)
	}

	# Multiple simultaneous violations are collected rather than dropped.
	err_multi <- tryCatch(
		fetwfeWithSimulatedData(sim, lambda.min = 1.5, nlambda = 0),
		error = identity
	)
	expect_s3_class(err_multi, "error")
	expect_match(
		conditionMessage(err_multi),
		"lambda.min is the ratio of the smallest to largest penalty and must be in [0, 1); got 1.5",
		fixed = TRUE
	)
	expect_match(
		conditionMessage(err_multi),
		"nlambda must be an integer >= 1; got 0",
		fixed = TRUE
	)

	# Extreme lambda.max / lambda_unit underflow and overflow fail cleanly.
	sim_huge <- sim
	sim_huge$sig_eps_sq <- 1e20
	expect_error(
		fetwfeWithSimulatedData(sim_huge, lambda.max = 1e-315),
		"lambda.max underflowed or overflowed after response-scale normalization",
		fixed = TRUE
	)
	sim_tiny <- sim
	sim_tiny$sig_eps_sq <- 1e-200
	expect_error(
		fetwfeWithSimulatedData(sim_tiny, lambda.max = 1e250),
		"lambda.max underflowed or overflowed after response-scale normalization",
		fixed = TRUE
	)

	# nlambda = 1 paired with lambda.min = 0 rejected for all q and both CV and BIC.
	for (qval in c(0.5, 1)) {
		for (sel in c("cv", "bic")) {
			expect_error(
				fetwfeWithSimulatedData(
					sim,
					q = qval,
					lambda_selection = sel,
					nlambda = 1L,
					lambda.min = 0
				),
				"lambda.min cannot be 0 when nlambda is 1 (a single-penalty grid must have a positive penalty)",
				fixed = TRUE
			)
			expect_error(
				betwfeWithSimulatedData(
					sim,
					q = qval,
					lambda_selection = sel,
					nlambda = 1L,
					lambda.min = 0
				),
				"lambda.min cannot be 0 when nlambda is 1 (a single-penalty grid must have a positive penalty)",
				fixed = TRUE
			)
		}
	}
})

test_that("end-to-end nlambda_eff forwarding and internal helper edge branches are guarded (#701)", {
	# 1. End-to-end nlambda_eff > 100L reaches both BIC and CV solvers on strong-trend fits.
	d80 <- .lg701_sim(trend = 80)
	orig_fit_bic <- fetwfe:::.fit_bridge_with_lambda_path
	seen_bic_nlambda <- NA_integer_
	testthat::with_mocked_bindings(
		.fit_bridge_with_lambda_path = function(..., nlambda) {
			seen_bic_nlambda <<- nlambda
			orig_fit_bic(..., nlambda = nlambda)
		},
		.package = "fetwfe",
		{
			fetwfeWithSimulatedData(d80$sim, lambda_selection = "bic")
		}
	)
	expect_gt(seen_bic_nlambda, 100L)

	orig_cv <- fetwfe:::getBetaCV
	seen_cv_nlambda <- NA_integer_
	testthat::with_mocked_bindings(
		getBetaCV = function(..., nlambda) {
			seen_cv_nlambda <<- nlambda
			orig_cv(..., nlambda = nlambda)
		},
		.package = "fetwfe",
		{
			fetwfeWithSimulatedData(
				d80$sim,
				lambda_selection = "cv",
				cv_folds = 3L
			)
		}
	)
	expect_gt(seen_cv_nlambda, 100L)
	expect_identical(seen_cv_nlambda, seen_bic_nlambda)

	# 2. .resolve_lambda_grid_defaults(): exact sigma_ref = 1 when sig_eps_sq > 0 on noiseless data,
	#    collinear rank-deficient df_ols = n - qr_x$rank when n = p + 1, and q = 1 sub-1e-6 SD column.
	set.seed(7018L)
	X_nl <- matrix(stats::rnorm(80L * 4L), nrow = 80L, ncol = 4L)
	y_nl <- 50 * X_nl[, 1L]
	cfg_nl <- fetwfe:::.resolve_lambda_grid_defaults(
		X_real = X_nl,
		y_real = y_nl,
		q = 0.5,
		lambda.max = NA_real_,
		lambda.min = NA_real_,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	lmax_nl <- fetwfe:::.bridge_lambda_max(X_nl, y_nl, 0.5)
	expected_nl <- 0.005 *
		(sqrt(2 * log(4) / 80) * (0.35^(1 - 0.5)) / 0.5) /
		lmax_nl
	expect_equal(cfg_nl$lambda.min, expected_nl, tolerance = 1e-12)

	# Collinear X with n = p + 1 (n = 11, p = 10, rank(cbind(1, X)) = 6 => df_ols = 5, n - p - 1 = 0).
	set.seed(7019L)
	X_base5 <- matrix(stats::rnorm(11L * 5L), nrow = 11L, ncol = 5L)
	X_col10 <- cbind(X_base5, X_base5)
	y_col10 <- 200 * X_col10[, 1L] + stats::rnorm(11L, sd = 0.5)
	qr_c <- qr(cbind(1, X_col10))
	expect_identical(qr_c$rank, 6L)
	sigma_ols_exp <- sqrt(sum(qr.resid(qr_c, y_col10)^2) / (11L - qr_c$rank))
	lmax_col10 <- fetwfe:::.bridge_lambda_max(X_col10, y_col10, 0.5)
	expected_col10 <- 0.005 *
		(sigma_ols_exp * sqrt(2 * log(10) / 11) * (0.35^(1 - 0.5)) / 0.5) /
		lmax_col10
	cfg_col10 <- fetwfe:::.resolve_lambda_grid_defaults(
		X_real = X_col10,
		y_real = y_col10,
		q = 0.5,
		lambda.max = NA_real_,
		lambda.min = NA_real_,
		nlambda = 100L,
		sig_eps_sq = NA_real_
	)
	expect_equal(cfg_col10$lambda.min, expected_col10, tolerance = 1e-12)

	# q = 1 with a column whose SD is 1e-8 (0 < sd <= 1e-6): .lasso_lambda_max() keeps it,
	# whereas .bridge_lambda_max() filters sd <= 1e-6.
	set.seed(7023L)
	X_tiny <- matrix(stats::rnorm(80L * 3L), nrow = 80L, ncol = 3L)
	X_tiny[, 1L] <- X_tiny[, 1L] * 1e-8
	y_tiny <- 1e4 * (X_tiny[, 1L] / 1e-8) + stats::rnorm(80L)
	cfg_q1_tiny <- fetwfe:::.resolve_lambda_grid_defaults(
		X_real = X_tiny,
		y_real = y_tiny,
		q = 1,
		lambda.max = NA_real_,
		lambda.min = NA_real_,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expected_q1_tiny <- max(
		1e-8,
		min(
			1e-4,
			0.005 *
				sqrt(2 * log(3) / 80) /
				fetwfe:::.lasso_lambda_max(X_tiny, y_tiny)
		)
	)
	expect_equal(cfg_q1_tiny$lambda.min, expected_q1_tiny, tolerance = 1e-12)
	expect_lt(cfg_q1_tiny$lambda.min, 1e-4)

	# 3. 0 < gamma < 1 lambda_min_ratio precedence and high-dim fallback in CV helpers.
	d0 <- .lg701_sim(trend = 0)
	fit_ref <- fetwfeWithSimulatedData(d0$sim, lambda_selection = "bic")
	X_s <- fetwfe:::my_scale(fit_ref$internal$X_final)
	y_s <- fit_ref$internal$y_final
	X_ridge <- diag(1e-4, ncol(X_s))

	cvg_lmr <- fetwfe:::.cv_grpreg_label_free(
		X = X_s,
		y = y_s,
		N = fit_ref$N,
		T = fit_ref$T,
		gamma = 0.5,
		cv_folds = 3L,
		cv_seed = 1L,
		lambda_min_ratio = 0.05,
		lambda.min = 0.2,
		nlambda = 15L
	)
	expect_equal(
		min(cvg_lmr$lambda) / max(cvg_lmr$lambda),
		0.05,
		tolerance = 1e-10
	)

	cva_lmr <- fetwfe:::.cv_augmented_label_free(
		X_real = X_s,
		y_real = y_s,
		X_ridge = X_ridge,
		N = fit_ref$N,
		T = fit_ref$T,
		gamma = 0.5,
		cv_folds = 3L,
		cv_seed = 1L,
		lambda_min_ratio = 0.05,
		lambda.min = 0.2,
		nlambda = 15L
	)
	expect_equal(
		min(cva_lmr$lambda) / max(cva_lmr$lambda),
		0.05,
		tolerance = 1e-10
	)

	set.seed(7020L)
	X_hd_s <- matrix(stats::rnorm(12L * 15L), nrow = 12L, ncol = 15L)
	y_hd_s <- stats::rnorm(12L)
	cvg_hd <- fetwfe:::.cv_grpreg_label_free(
		X = X_hd_s,
		y = y_hd_s,
		N = 4L,
		T = 3L,
		gamma = 0.5,
		cv_folds = 3L,
		cv_seed = 1L,
		lambda.min = NA_real_,
		nlambda = 15L
	)
	expect_equal(
		min(cvg_hd$lambda) / max(cvg_hd$lambda),
		0.05,
		tolerance = 1e-10
	)

	# 4. 1-column nlambda = 1L q = 1 CV bypass (p_orig and $lambda) and augmented q = 1 null problem.
	set.seed(7021L)
	X_1col <- matrix(stats::rnorm(30L), nrow = 30L, ncol = 1L)
	y_1col <- 2 * X_1col[, 1L] + stats::rnorm(30L)
	cvl_1col <- fetwfe:::.cv_lasso_glmnet_label_free(
		X = X_1col,
		y = y_1col,
		N = 10L,
		T = 3L,
		cv_folds = 3L,
		cv_seed = 1L,
		nlambda = 1L
	)
	expect_identical(nrow(cvl_1col$fit$beta), 2L)
	expect_equal(cvl_1col$lambda, cvl_1col$lambda.min, tolerance = 1e-12)

	# Orthogonal X_orth (X^T (y - mean(y)) == 0) triggers grid$is_null on augmented q = 1 CV,
	# short-circuiting before .fit_augmented_path_centered() and returning exact zero slopes even at lambda.min = 0.
	set.seed(7022L)
	X_orth <- matrix(stats::rnorm(30L * 3L), nrow = 30L, ncol = 3L)
	y_orth <- qr.resid(qr(cbind(1, X_orth)), stats::rnorm(30L))
	cva_null <- testthat::with_mocked_bindings(
		.fit_augmented_path_centered = function(...) {
			stop("unexpected augmented fit on null problem")
		},
		.package = "fetwfe",
		fetwfe:::.cv_augmented_label_free(
			X_real = X_orth,
			y_real = y_orth,
			X_ridge = diag(1e-4, 3L),
			N = 10L,
			T = 3L,
			gamma = 1,
			cv_folds = 3L,
			cv_seed = 1L,
			lambda.min = 0,
			nlambda = 10L
		)
	)
	expect_equal(cva_null$lambda.min, cva_null$lambda[1L], tolerance = 1e-12)
	expect_equal(
		as.numeric(cva_null$fit$beta[-1L, 1L]),
		rep(0, 3L),
		tolerance = 1e-12
	)
	expect_identical(
		sum(cva_null$fit$beta[-1L, ncol(cva_null$fit$beta)] != 0),
		0L
	)
})

test_that("bridge warm-start helpers, convergence trial gate, and error/truncation fallbacks work cleanly (#701)", {
	set.seed(7030L)
	X_ok <- matrix(stats::rnorm(80L * 5L), nrow = 80L, ncol = 5L)
	y_ok <- 50 * X_ok[, 1L] + stats::rnorm(80L)

	# .bridge_trial_max_iter() scales 1e10 / (n * p), caps at 50000L, floors at 2000L,
	# and handles non-positive / non-finite work cleanly.
	expect_identical(fetwfe:::.bridge_trial_max_iter(80L, 5L), 50000L)
	expect_identical(fetwfe:::.bridge_trial_max_iter(1386L, 908L), 7946L)
	expect_identical(fetwfe:::.bridge_trial_max_iter(90000L, 200L), 2000L)
	expect_identical(fetwfe:::.bridge_trial_max_iter(1e6, 1e6), 2000L)
	expect_identical(fetwfe:::.bridge_trial_max_iter(0L, 5L), 50000L)
	expect_identical(fetwfe:::.bridge_trial_max_iter(Inf, 5L), 50000L)

	# .bridge_path_complete() verifies non-NULL, full length, and finite sum(iter) < max_iter.
	expect_false(fetwfe:::.bridge_path_complete(NULL, 3L, max_iter = 100L))
	expect_false(fetwfe:::.bridge_path_complete(
		list(lambda = c(1, 2), iter = c(10L, 10L)),
		3L,
		max_iter = 100L
	))
	expect_false(fetwfe:::.bridge_path_complete(
		list(lambda = c(1, 2, 3), iter = c(10L, 100L, 10L)),
		3L,
		max_iter = 100L
	))
	expect_false(fetwfe:::.bridge_path_complete(
		list(lambda = c(1, 2, 3), iter = c(10L, NA_integer_, 10L)),
		3L,
		max_iter = 100L
	))
	expect_false(fetwfe:::.bridge_path_complete(
		list(lambda = c(1, 2, 3), iter = c(10L, 10L)),
		3L,
		max_iter = 100L
	))
	expect_false(fetwfe:::.bridge_path_complete(
		list(lambda = c(1, 2), iter = c(60L, 40L)),
		2L,
		max_iter = 100L
	))
	expect_true(fetwfe:::.bridge_path_complete(
		list(lambda = c(1, 2, 3), iter = c(10L, 80L, 5L)),
		3L,
		max_iter = 100L
	))
	expect_true(fetwfe:::.bridge_path_complete(
		list(lambda = c(1, 2, 3)),
		3L,
		max_iter = 100L
	))

	# .bridge_trial_converges() guards bad penalties, catches errors, checks max_iter,
	# and succeeds on convergent penalties.
	expect_no_warning(expect_false(fetwfe:::.bridge_trial_converges(
		X_ok,
		y_ok,
		0.5,
		numeric(0),
		1000L
	)))
	expect_no_warning(expect_false(fetwfe:::.bridge_trial_converges(
		X_ok,
		y_ok,
		0.5,
		c(0, 0.1),
		1000L
	)))
	expect_no_warning(expect_false(fetwfe:::.bridge_trial_converges(
		X_ok,
		y_ok,
		0.5,
		c(NA_real_, 0.1),
		1000L
	)))
	expect_no_warning(expect_false(fetwfe:::.bridge_trial_converges(
		X_ok,
		y_ok,
		0.5,
		c(Inf, 0.1),
		1000L
	)))
	expect_no_warning(expect_false(fetwfe:::.bridge_trial_converges(
		X_ok,
		y_ok,
		0.5,
		c(1e-6, 1e-4),
		max_iter = 1L
	)))
	expect_no_warning(expect_true(fetwfe:::.bridge_trial_converges(
		X_ok,
		y_ok,
		0.5,
		c(1e-6, 1e-4),
		max_iter = 50000L
	)))
	seen_trial_mi <- NA_integer_
	trial_mock_res <- testthat::with_mocked_bindings(
		gBridge = function(..., lambda, max.iter) {
			seen_trial_mi <<- max.iter
			list(lambda = lambda, iter = c(10L, max.iter))
		},
		.package = "grpreg",
		fetwfe:::.bridge_trial_converges(
			X_ok,
			y_ok,
			0.5,
			c(1e-6, 1e-4),
			max_iter = 77L
		)
	)
	expect_identical(seen_trial_mi, 77L)
	expect_false(trial_mock_res)

	# .resolve_lambda_grid_defaults() two-step convergence trial:
	# (a) convergent widened 0 < q < 1 auto grid gets warm_start = TRUE (including rank-deficient X).
	cfg_ws <- fetwfe:::.resolve_lambda_grid_defaults(
		X_ok,
		y_ok,
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expect_true(cfg_ws$warm_start)
	expect_lt(cfg_ws$lambda.min, 1e-3)
	expect_gt(cfg_ws$nlambda, 100L)

	X_rankdef <- cbind(X_ok[, 1:4], X_ok[, 1L])
	cfg_rd <- fetwfe:::.resolve_lambda_grid_defaults(
		X_rankdef,
		y_ok,
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expect_true(cfg_rd$warm_start)
	expect_lt(cfg_rd$lambda.min, 1e-3)

	# (b) Trial 1 (warm-start penalties) fails, Trial 2 (widened min penalty) passes:
	# keeps widened ratio and scaled nlambda, sets warm_start = FALSE, and forwards
	# exact (n, p), X_real, q, lam_trial values, and trial_max_iter to both trials.
	lmax_ok <- fetwfe:::.bridge_lambda_max(X_ok, y_ok, gamma = 0.5)
	seen_tmi_np <- NULL
	trial_calls_b <- list()
	cfg_trial_b <- testthat::with_mocked_bindings(
		.bridge_trial_max_iter = function(n, p) {
			seen_tmi_np <<- c(n, p)
			1234L
		},
		.bridge_trial_converges = function(X, y, gamma, lam_trial, max_iter) {
			trial_calls_b[[length(trial_calls_b) + 1L]] <<- list(
				X = X,
				gamma = gamma,
				lam_trial = lam_trial,
				max_iter = max_iter
			)
			length(lam_trial) == 1L
		},
		.package = "fetwfe",
		fetwfe:::.resolve_lambda_grid_defaults(
			X_ok,
			y_ok,
			q = 0.5,
			lambda.max = NA,
			lambda.min = NA,
			nlambda = 100L,
			sig_eps_sq = 1
		)
	)
	expect_identical(seen_tmi_np, c(nrow(X_ok), ncol(X_ok)))
	expect_length(trial_calls_b, 2L)
	expect_identical(trial_calls_b[[1L]]$X, X_ok)
	expect_identical(trial_calls_b[[1L]]$gamma, 0.5)
	expect_equal(
		trial_calls_b[[1L]]$lam_trial,
		c(1e-4, 1e-2) * cfg_ws$lambda.min * lmax_ok,
		tolerance = 1e-12
	)
	expect_identical(trial_calls_b[[1L]]$max_iter, 1234L)
	expect_identical(trial_calls_b[[2L]]$X, X_ok)
	expect_identical(trial_calls_b[[2L]]$gamma, 0.5)
	expect_equal(
		trial_calls_b[[2L]]$lam_trial,
		cfg_ws$lambda.min * lmax_ok,
		tolerance = 1e-12
	)
	expect_identical(trial_calls_b[[2L]]$max_iter, 1234L)
	expect_false(cfg_trial_b$warm_start)
	expect_equal(cfg_trial_b$lambda.min, cfg_ws$lambda.min)
	expect_identical(cfg_trial_b$nlambda, cfg_ws$nlambda)

	# (c) Both Trial 1 and Trial 2 fail: falls back to baseline ratio, nlambda = 100L, warm_start = FALSE.
	trial_calls_c <- 0L
	cfg_trial_c <- testthat::with_mocked_bindings(
		.bridge_trial_converges = function(X, y, gamma, lam_trial, max_iter) {
			trial_calls_c <<- trial_calls_c + 1L
			FALSE
		},
		.package = "fetwfe",
		fetwfe:::.resolve_lambda_grid_defaults(
			X_ok,
			y_ok,
			q = 0.5,
			lambda.max = NA,
			lambda.min = NA,
			nlambda = 100L,
			sig_eps_sq = 1
		)
	)
	expect_identical(trial_calls_c, 2L)
	expect_false(cfg_trial_c$warm_start)
	expect_identical(cfg_trial_c$lambda.min, 1e-3)
	expect_identical(cfg_trial_c$nlambda, 100L)

	# Non-widened, q = 1, and explicit lambda.min/lambda.max skip the trial cleanly.
	cfg_q1 <- fetwfe:::.resolve_lambda_grid_defaults(
		X_ok,
		y_ok,
		q = 1,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expect_false(cfg_q1$warm_start)

	cfg_unwidened <- fetwfe:::.resolve_lambda_grid_defaults(
		X_ok,
		0.05 * stats::rnorm(80L),
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expect_false(cfg_unwidened$warm_start)

	cfg_expl <- fetwfe:::.resolve_lambda_grid_defaults(
		X_ok,
		y_ok,
		q = 0.5,
		lambda.max = NA,
		lambda.min = 1e-3,
		nlambda = 100L,
		sig_eps_sq = 1
	)
	expect_false(cfg_expl$warm_start)

	# .prepend_bridge_warm_start() and .strip_*_warm_start() contracts.
	lam <- c(1e-3, 1e-2, 1e-1)
	ws <- fetwfe:::.prepend_bridge_warm_start(lam)
	expect_identical(ws$n_warm, 2L)
	expect_equal(ws$lambda, c(1e-7, 1e-5, lam), tolerance = 1e-12)

	ws_uf <- fetwfe:::.prepend_bridge_warm_start(c(1e-323, 1))
	expect_identical(ws_uf$n_warm, 0L)
	expect_equal(ws_uf$lambda, c(1e-323, 1))

	mock_fit <- list(
		beta = matrix(seq_len(15L), nrow = 3L, ncol = 5L),
		lambda = ws$lambda,
		df = c(2L, 2L, 2L, 1L, 0L),
		deviance = c(0.1, 0.2, 0.3, 0.4, 0.5),
		loss = c(1, 2, 3, 4, 5),
		iter = c(10L, 11L, 12L, 13L, 14L)
	)
	expect_identical(fetwfe:::.strip_bridge_warm_start(mock_fit, 0L), mock_fit)
	stripped <- fetwfe:::.strip_bridge_warm_start(mock_fit, 2L)
	expect_equal(stripped$lambda, lam)
	expect_identical(ncol(stripped$beta), 3L)
	expect_identical(stripped$df, c(2L, 1L, 0L))
	expect_equal(stripped$deviance, c(0.3, 0.4, 0.5))
	expect_equal(stripped$loss, c(3, 4, 5))
	expect_identical(stripped$iter, c(12L, 13L, 14L))

	mock_cv <- list(
		lambda = ws$lambda,
		cve = c(0.01, 0.02, 0.5, 0.2, 0.9),
		cvse = c(0.1, 0.1, 0.2, 0.3, 0.4),
		fit = mock_fit,
		min = 1L,
		lambda.min = ws$lambda[1L]
	)
	expect_identical(fetwfe:::.strip_cv_warm_start(mock_cv, 0L), mock_cv)
	stripped_cv <- fetwfe:::.strip_cv_warm_start(mock_cv, 2L)
	expect_equal(stripped_cv$lambda, lam)
	expect_equal(stripped_cv$cve, c(0.5, 0.2, 0.9))
	expect_equal(stripped_cv$cvse, c(0.2, 0.3, 0.4))
	expect_identical(stripped_cv$min, 2L)
	expect_equal(stripped_cv$lambda.min, lam[2L])
	expect_equal(stripped_cv$fit$lambda, lam)

	# Full-fit and CV fallbacks: when warm-start errors OR is cut short (even past n_warm),
	# BIC and CV fall back cleanly to the unprefixed grid with exact q/gamma and .BRIDGE_EPS.
	X_ridge <- diag(1e-4, ncol(X_ok))
	calls_no_ws <- 0L
	seen_len_no_ws <- NA_integer_
	orig_aug <- fetwfe:::.fit_augmented_path_centered
	testthat::with_mocked_bindings(
		.fit_augmented_path_centered = function(
			X_real,
			y_real,
			X_ridge,
			q,
			lam_real,
			warn = TRUE
		) {
			calls_no_ws <<- calls_no_ws + 1L
			seen_len_no_ws <<- length(lam_real)
			orig_aug(X_real, y_real, X_ridge, q, lam_real, warn = warn)
		},
		.package = "fetwfe",
		fetwfe:::.fit_bridge_with_lambda_path(
			X_final_scaled = rbind(X_ok, X_ridge),
			y_final = c(y_ok, rep(0, ncol(X_ok))),
			q = 0.5,
			lambda.max = NA,
			lambda.min = 1e-4,
			nlambda = 10L,
			verbose = FALSE,
			n_real = nrow(X_ok),
			warm_start = FALSE
		)
	)
	expect_identical(calls_no_ws, 1L)
	expect_identical(seen_len_no_ws, 10L)

	# Augmented BIC: partial truncation (5 of 12) and error both trigger unprefixed fallback.
	for (mode in c("truncate", "error")) {
		calls_aug <- 0L
		fb_aug_q <- NA_real_
		warns_aug <- logical(0)
		fb_bic_aug <- testthat::with_mocked_bindings(
			.fit_augmented_path_centered = function(
				X_real,
				y_real,
				X_ridge,
				q,
				lam_real,
				warn = TRUE
			) {
				calls_aug <<- calls_aug + 1L
				warns_aug <<- c(warns_aug, warn)
				if (calls_aug == 1L) {
					if (mode == "error") {
						stop(
							"Algorithm failed to converge for any values of lambda."
						)
					}
					return(list(
						beta = matrix(0, nrow = ncol(X_real) + 1L, ncol = 5L),
						lambda = lam_real[1:5],
						iter = rep(1L, 5L)
					))
				}
				fb_aug_q <<- q
				orig_aug(X_real, y_real, X_ridge, q, lam_real, warn = warn)
			},
			.package = "fetwfe",
			fetwfe:::.fit_bridge_with_lambda_path(
				X_final_scaled = rbind(X_ok, X_ridge),
				y_final = c(y_ok, rep(0, ncol(X_ok))),
				q = 0.5,
				lambda.max = NA,
				lambda.min = 1e-4,
				nlambda = 10L,
				verbose = FALSE,
				n_real = nrow(X_ok),
				warm_start = TRUE
			)
		)
		expect_identical(calls_aug, 2L)
		expect_identical(warns_aug, c(FALSE, TRUE))
		expect_identical(fb_aug_q, 0.5)
		expect_length(fb_bic_aug$fit$lambda, 10L)
	}

	# Augmented CV: full-fit error, fold-fit error, and fold partial truncation all fall back cleanly.
	for (mode in c("full_error", "fold_error", "fold_truncate")) {
		calls_cva <- 0L
		fb_cv_aug <- testthat::with_mocked_bindings(
			.fit_augmented_path_centered = function(
				X_real,
				y_real,
				X_ridge,
				q,
				lam_real,
				warn = TRUE
			) {
				calls_cva <<- calls_cva + 1L
				if (length(lam_real) == 12L) {
					if (mode == "full_error" && calls_cva == 1L) {
						stop(
							"Algorithm failed to converge for any values of lambda."
						)
					}
					if (mode == "fold_error" && calls_cva == 2L) {
						stop(
							"Algorithm failed to converge for any values of lambda."
						)
					}
					if (mode == "fold_truncate" && calls_cva == 2L) {
						return(list(
							beta = matrix(
								0,
								nrow = ncol(X_real) + 1L,
								ncol = 5L
							),
							lambda = lam_real[1:5],
							iter = rep(1L, 5L)
						))
					}
				}
				orig_aug(X_real, y_real, X_ridge, q, lam_real, warn = warn)
			},
			.package = "fetwfe",
			fetwfe:::.cv_augmented_label_free(
				X_real = X_ok,
				y_real = y_ok,
				X_ridge = X_ridge,
				N = 16L,
				T = 5L,
				gamma = 0.5,
				cv_folds = 3L,
				cv_seed = 1L,
				lambda.min = 1e-4,
				nlambda = 10L,
				warm_start = TRUE
			)
		)
		expect_gt(calls_cva, 4L)
		expect_length(fb_cv_aug$lambda, 10L)
	}

	# Unaugmented BIC warm-start fallback on partial truncation, max.iter hit, and error.
	orig_gb <- grpreg::gBridge
	for (mode in c("truncate", "max_iter", "error")) {
		calls_gb <- 0L
		fb_gb_gamma <- NA_real_
		fb_gb_eps <- NA_real_
		fb_bic_unaug <- testthat::with_mocked_bindings(
			gBridge = function(..., gamma, lambda, eps) {
				calls_gb <<- calls_gb + 1L
				if (calls_gb == 1L) {
					if (mode == "error") {
						stop(
							"Algorithm failed to converge for any values of lambda."
						)
					}
					if (mode == "max_iter") {
						return(list(
							beta = matrix(
								0,
								nrow = ncol(X_ok) + 1L,
								ncol = length(lambda)
							),
							lambda = lambda,
							df = rep(0L, length(lambda)),
							iter = c(
								rep(1L, length(lambda) - 1L),
								fetwfe:::.BRIDGE_MAX_ITER
							)
						))
					}
					return(list(
						beta = matrix(0, nrow = ncol(X_ok) + 1L, ncol = 5L),
						lambda = lambda[1:5],
						df = rep(0L, 5L),
						iter = rep(1L, 5L)
					))
				}
				fb_gb_gamma <<- gamma
				fb_gb_eps <<- eps
				orig_gb(..., gamma = gamma, lambda = lambda, eps = eps)
			},
			.package = "grpreg",
			fetwfe:::.fit_bridge_with_lambda_path(
				X_final_scaled = X_ok,
				y_final = y_ok,
				q = 0.5,
				lambda.max = NA,
				lambda.min = 1e-4,
				nlambda = 10L,
				verbose = FALSE,
				warm_start = TRUE
			)
		)
		expect_identical(calls_gb, 2L)
		expect_identical(fb_gb_gamma, 0.5)
		expect_identical(fb_gb_eps, fetwfe:::.BRIDGE_EPS)
		expect_length(fb_bic_unaug$fit$lambda, 10L)
		expect_gt(max(abs(fb_bic_unaug$fit$beta[-1L, ])), 0)
	}

	# Unaugmented CV warm-start fallback on partial truncation, max.iter hit, and error.
	orig_cvg <- grpreg::cv.grpreg
	for (mode in c("truncate", "max_iter", "error")) {
		calls_cvg <- 0L
		fb_cvg_gamma <- NA_real_
		fb_cvg_eps <- NA_real_
		fb_cv_unaug <- testthat::with_mocked_bindings(
			cv.grpreg = function(..., gamma, lambda, eps) {
				calls_cvg <<- calls_cvg + 1L
				if (calls_cvg == 1L) {
					if (mode == "error") {
						stop(
							"Algorithm failed to converge for any values of lambda."
						)
					}
					if (mode == "max_iter") {
						return(list(
							lambda = lambda,
							cve = seq_along(lambda),
							cvse = rep(0.1, length(lambda)),
							min = 1L,
							lambda.min = lambda[1L],
							fit = list(
								beta = matrix(
									0,
									nrow = ncol(X_ok) + 1L,
									ncol = length(lambda)
								),
								lambda = lambda,
								iter = c(
									rep(1L, length(lambda) - 1L),
									fetwfe:::.BRIDGE_MAX_ITER
								)
							)
						))
					}
					return(list(
						lambda = lambda[1:5],
						cve = seq_len(5L),
						cvse = rep(0.1, 5L),
						min = 1L,
						lambda.min = lambda[1L],
						fit = list(
							beta = matrix(
								0,
								nrow = ncol(X_ok) + 1L,
								ncol = length(lambda)
							),
							lambda = lambda,
							iter = rep(1L, length(lambda))
						)
					))
				}
				fb_cvg_gamma <<- gamma
				fb_cvg_eps <<- eps
				orig_cvg(..., gamma = gamma, lambda = lambda, eps = eps)
			},
			.package = "grpreg",
			fetwfe:::.cv_grpreg_label_free(
				X = X_ok,
				y = y_ok,
				N = 16L,
				T = 5L,
				gamma = 0.5,
				cv_folds = 3L,
				cv_seed = 1L,
				lambda.min = 1e-4,
				nlambda = 10L,
				warm_start = TRUE
			)
		)
		expect_identical(calls_cvg, 2L)
		expect_identical(fb_cvg_gamma, 0.5)
		expect_identical(fb_cvg_eps, fetwfe:::.BRIDGE_EPS)
		expect_length(fb_cv_unaug$lambda, 10L)
		expect_gt(max(abs(fb_cv_unaug$fit$beta[-1L, ])), 0)
	}

	# ws$n_warm == 0L pass-through in .cv_grpreg_label_free() when lam_grid[1L] == 0.
	cvg_ws0 <- fetwfe:::.cv_grpreg_label_free(
		X = X_ok,
		y = y_ok,
		N = 16L,
		T = 5L,
		gamma = 0.5,
		cv_folds = 3L,
		cv_seed = 1L,
		lambda.min = 0,
		nlambda = 3L,
		warm_start = TRUE
	)
	expect_length(cvg_ws0$lambda, 3L)

	# Rank-deficient divorce with a small trend crossing ratio < 0.001 keeps warm_start = FALSE.
	skip_on_cran()
	skip_if_not_installed("bacondecomp")
	data("divorce", package = "bacondecomp", envir = environment())
	div_tr <- divorce[divorce$sex == 2, ]
	div_tr$suiciderate_elast_jag <- div_tr$suiciderate_elast_jag +
		0.02 * (div_tr$year - min(div_tr$year))
	seen_div_ws <- NA
	orig_fit_path <- fetwfe:::.fit_bridge_with_lambda_path
	testthat::with_mocked_bindings(
		.fit_bridge_with_lambda_path = function(..., warm_start = FALSE) {
			seen_div_ws <<- warm_start
			orig_fit_path(..., warm_start = warm_start)
		},
		.package = "fetwfe",
		suppressWarnings(fetwfe(
			pdata = div_tr,
			time_var = "year",
			unit_var = "st",
			treatment = "changed",
			covs = c("murderrate", "lnpersinc", "afdcrolls"),
			response = "suiciderate_elast_jag",
			q = 0.5,
			sig_eps_sq = 0.0344,
			sig_eps_c_sq = 0.1507,
			lambda_selection = "bic"
		))
	)
	expect_false(seen_div_ws)
})

test_that("betwfe recovers accurate ATT on longer T = 8 and T = 12 panels and one-unit cohorts with strong common trends (#701)", {
	skip_on_cran()
	# T = 8, N = 200, seed = 45, trend = 80: error <= 0.6 SEs with warm-start (> 9 SEs without).
	cf8 <- genCoefs(
		G = 4L,
		T = 8L,
		d = 2L,
		density = 0.3,
		eff_size = 2,
		seed = 45L
	)
	sim8 <- simulateData(
		cf8,
		N = 200L,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 45L
	)
	sim8$pdata[[sim8$response]] <- sim8$pdata[[sim8$response]] +
		80 * sim8$pdata[[sim8$time_var]]
	w8 <- sim8$indep_counts[-1L] / sum(sim8$indep_counts[-1L])
	true_att8 <- sum(w8 * getTes(cf8)$actual_cohort_tes)

	seen_ws_bic <- FALSE
	orig_fit_bic <- fetwfe:::.fit_bridge_with_lambda_path
	be8_bic <- testthat::with_mocked_bindings(
		.fit_bridge_with_lambda_path = function(..., warm_start = FALSE) {
			seen_ws_bic <<- warm_start
			orig_fit_bic(..., warm_start = warm_start)
		},
		.package = "fetwfe",
		expect_no_warning(betwfeWithSimulatedData(
			sim8,
			lambda_selection = "bic"
		))
	)
	expect_true(seen_ws_bic)
	expect_lt(abs(be8_bic$att_hat - true_att8), 2 * be8_bic$att_se)

	seen_ws_cv <- FALSE
	orig_cv <- fetwfe:::getBetaCV
	be8_cv <- testthat::with_mocked_bindings(
		getBetaCV = function(..., warm_start = FALSE) {
			seen_ws_cv <<- warm_start
			orig_cv(..., warm_start = warm_start)
		},
		.package = "fetwfe",
		expect_no_warning(betwfeWithSimulatedData(
			sim8,
			lambda_selection = "cv",
			cv_folds = 5L
		))
	)
	expect_true(seen_ws_cv)
	expect_lt(abs(be8_cv$att_hat - true_att8), 2 * be8_cv$att_se)

	be8_ridge <- expect_no_warning(betwfeWithSimulatedData(
		sim8,
		lambda_selection = "cv",
		cv_folds = 5L,
		add_ridge = TRUE
	))
	expect_lt(abs(be8_ridge$att_hat - true_att8), 2 * be8_ridge$att_se)

	# T = 12, N = 100, density = 0.2, eff_size = 1, seed = 2, trend = 80:
	# error <= 0.6 SEs with warm-start (> 13 SEs without).
	cf12 <- genCoefs(
		G = 4L,
		T = 12L,
		d = 1L,
		density = 0.2,
		eff_size = 1,
		seed = 2L
	)
	sim12 <- simulateData(
		cf12,
		N = 100L,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 2L
	)
	sim12$pdata[[sim12$response]] <- sim12$pdata[[sim12$response]] +
		80 * sim12$pdata[[sim12$time_var]]
	w12 <- sim12$indep_counts[-1L] / sum(sim12$indep_counts[-1L])
	true_att12 <- sum(w12 * getTes(cf12)$actual_cohort_tes)

	be12_cv <- expect_no_warning(betwfeWithSimulatedData(
		sim12,
		lambda_selection = "cv",
		cv_folds = 5L
	))
	expect_lt(abs(be12_cv$att_hat - true_att12), 2 * be12_cv$att_se)

	# One-unit cohort makes the design rank-deficient; convergence trial still enables
	# warm-start and recovers accurate ATT (> 8 SEs off without warm-start).
	pd12 <- sim12$pdata
	cohorts12 <- tapply(
		ifelse(pd12$treatment == 1, pd12$time, Inf),
		pd12$unit,
		min
	)
	g1 <- sort(unique(cohorts12[is.finite(cohorts12)]))[1L]
	drop_u <- names(cohorts12)[cohorts12 == g1][-1L]
	pd1u <- pd12[!(pd12$unit %in% drop_u), ]
	w_tab <- table(cohorts12[!(names(cohorts12) %in% drop_u)])
	w_tr <- as.numeric(w_tab[names(w_tab) != "Inf"])
	true_att_1u <- sum((w_tr / sum(w_tr)) * getTes(cf12)$actual_cohort_tes)

	seen_ws_1u <- FALSE
	be12_1u <- testthat::with_mocked_bindings(
		getBetaCV = function(..., warm_start = FALSE) {
			seen_ws_1u <<- warm_start
			orig_cv(..., warm_start = warm_start)
		},
		.package = "fetwfe",
		expect_no_warning(betwfe(
			pdata = pd1u,
			time_var = sim12$time_var,
			unit_var = sim12$unit_var,
			treatment = sim12$treatment,
			covs = sim12$covs,
			response = sim12$response,
			sig_eps_sq = 1,
			sig_eps_c_sq = 1,
			lambda_selection = "cv",
			cv_folds = 5L
		))
	)
	expect_true(seen_ws_1u)
	expect_lt(abs(be12_1u$att_hat - true_att_1u), 2 * be12_1u$att_se)
})

test_that("uncentered high-mean covariates (birth year) fit cleanly without stalling or erroring, and lambda.max-only boundary warning flags over-shrinkage (#701)", {
	skip_on_cran()
	cf_by <- genCoefs(
		G = 3L,
		T = 6L,
		d = 1L,
		density = 0.5,
		eff_size = 2,
		seed = 1L
	)
	sim_by <- simulateData(
		cf_by,
		N = 100L,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 1L
	)
	w_by <- sim_by$indep_counts[-1L] / sum(sim_by$indep_counts[-1L])
	true_att_by <- sum(w_by * getTes(cf_by)$actual_cohort_tes)

	# sd = 4 birth-year covariate previously threw gBridge convergence error on default fits.
	sim_by4 <- sim_by
	sim_by4$pdata[[sim_by4$covs[1L]]] <- round(
		1970 + 4 * sim_by4$pdata[[sim_by4$covs[1L]]]
	)
	fe_by4 <- expect_no_warning(fetwfeWithSimulatedData(sim_by4, cv_folds = 5L))
	expect_lt(abs(fe_by4$att_hat - true_att_by), 2 * fe_by4$att_se)

	be_by4 <- expect_no_warning(betwfeWithSimulatedData(sim_by4, cv_folds = 5L))
	expect_lt(abs(be_by4$att_hat - true_att_by), 2 * be_by4$att_se)

	fe_by4_bic <- expect_no_warning(fetwfeWithSimulatedData(
		sim_by4,
		lambda_selection = "bic"
	))
	expect_lt(abs(fe_by4_bic$att_hat - true_att_by), 2 * fe_by4_bic$att_se)

	fe_by4_ridge <- expect_no_warning(fetwfeWithSimulatedData(
		sim_by4,
		add_ridge = TRUE,
		cv_folds = 5L
	))
	expect_lt(abs(fe_by4_ridge$att_hat - true_att_by), 2 * fe_by4_ridge$att_se)

	fe_by4_nogls <- expect_no_warning(fetwfeWithSimulatedData(
		sim_by4,
		gls = FALSE,
		cv_folds = 5L
	))
	expect_lt(abs(fe_by4_nogls$att_hat - true_att_by), 0.5)

	fe_by4_q09 <- expect_no_warning(fetwfeWithSimulatedData(
		sim_by4,
		q = 0.9,
		cv_folds = 5L
	))
	expect_lt(abs(fe_by4_q09$att_hat - true_att_by), 2 * fe_by4_q09$att_se)

	# sd = 8 birth-year covariate: Trial 2 rejects the widened grid and falls back cleanly
	# to the baseline 1e-3 ratio without stalling.
	sim_by8 <- sim_by
	sim_by8$pdata[[sim_by8$covs[1L]]] <- round(
		1970 + 8 * sim_by8$pdata[[sim_by8$covs[1L]]]
	)
	fe_by8 <- expect_no_warning(fetwfeWithSimulatedData(
		sim_by8,
		lambda_selection = "bic"
	))
	expect_equal(fe_by8$lambda.min / fe_by8$lambda.max, 1e-3, tolerance = 1e-6)
	expect_lt(abs(fe_by8$att_hat - true_att_by), 2 * fe_by8$att_se)

	# Supplying lambda.max alone skips automatic widening, so hitting the grid floor
	# emits the stronger "Treatment-effect estimates may be over-shrunk" wording.
	d80 <- .lg701_sim(trend = 80)
	expect_warning(
		betwfeWithSimulatedData(
			d80$sim,
			lambda.max = 200,
			lambda_selection = "bic"
		),
		"Treatment-effect estimates may be over-shrunk",
		fixed = TRUE
	)
})
