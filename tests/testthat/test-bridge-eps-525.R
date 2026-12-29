# Direct wiring checks for internal `grpreg` bridge solver tolerance and
# iteration cap (#525; paper Eq. `opt.prob`).

test_that("internal bridge solver constants match tightened tolerance and cap (#525)", {
	expect_identical(fetwfe:::.BRIDGE_EPS, 1e-5)
	expect_identical(fetwfe:::.BRIDGE_MAX_ITER, 1000000L)
})

test_that("all grpreg bridge routes forward eps = 1e-5 and max.iter = 1000000L (#525)", {
	coefs <- genCoefs(
		G = 2L,
		T = 4L,
		d = 0L,
		density = 0.5,
		eff_size = 1.5,
		seed = 525L
	)
	sim <- simulateData(
		coefs,
		N = 40L,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 525L
	)

	real_cv <- grpreg::cv.grpreg
	real_gb <- grpreg::gBridge
	cv_calls <- list()
	gb_calls <- list()

	testthat::with_mocked_bindings(
		cv.grpreg = function(...) {
			a <- list(...)
			cv_calls[[length(cv_calls) + 1L]] <<- list(
				has_eps = "eps" %in% names(a),
				eps = a[["eps"]],
				has_max_iter = "max.iter" %in% names(a),
				max.iter = a[["max.iter"]]
			)
			real_cv(...)
		},
		gBridge = function(...) {
			a <- list(...)
			gb_calls[[length(gb_calls) + 1L]] <<- list(
				has_eps = "eps" %in% names(a),
				eps = a[["eps"]],
				has_max_iter = "max.iter" %in% names(a),
				max.iter = a[["max.iter"]],
				has_nlambda = "nlambda" %in% names(a),
				nlambda = a[["nlambda"]],
				has_lambda_max = "lambda.max" %in% names(a),
				lambda.max = a[["lambda.max"]],
				has_lambda_min = "lambda.min" %in% names(a),
				lambda.min = a[["lambda.min"]],
				is_trial = identical(a[["warn"]], FALSE) &&
					length(a[["lambda"]]) <= 2L,
				nrow_X = nrow(a[["X"]]),
				ncol_X = ncol(a[["X"]])
			)
			real_gb(...)
		},
		.package = "grpreg",
		{
			fit_f_cv <- fetwfeWithSimulatedData(sim, cv_folds = 3L)
			invisible(fetwfeWithSimulatedData(sim, lambda_selection = "bic"))
			invisible(betwfeWithSimulatedData(sim, cv_folds = 3L))
			invisible(betwfeWithSimulatedData(sim, lambda_selection = "bic"))
			n_cv_before_q1 <- length(cv_calls)
			n_gb_before_q1 <- length(gb_calls)
			invisible(fetwfe:::.fit_q1_nuisance(
				X_final = fit_f_cv$internal$X_final,
				y_final = fit_f_cv$internal$y_final,
				N = fit_f_cv$N,
				T = fit_f_cv$T,
				cv_folds = 3L
			))
			n_cv_after_q1 <- length(cv_calls)
			n_gb_after_q1 <- length(gb_calls)

			n_gb_before_direct <- length(gb_calls)
			X_s <- fetwfe:::my_scale(fit_f_cv$internal$X_final)
			y_s <- fit_f_cv$internal$y_final
			direct_cases <- list(
				list(lmax = NA_real_, lmin = NA_real_),
				list(lmax = 1.5, lmin = NA_real_),
				list(lmax = NA_real_, lmin = 0.05),
				list(lmax = 1.5, lmin = 0.05)
			)
			for (cs in direct_cases) {
				expect_no_warning(fetwfe:::.fit_bridge_with_lambda_path(
					X_final_scaled = X_s,
					y_final = y_s,
					q = 0.5,
					lambda.max = cs$lmax,
					lambda.min = cs$lmin,
					nlambda = 5L,
					verbose = FALSE
				))
			}
		}
	)

	# Both q = 0.5 CV routes call grpreg::cv.grpreg(); .fit_q1_nuisance()
	# routes to glmnet (#617) and adds zero grpreg calls.
	expect_identical(n_cv_before_q1, 2L)
	expect_identical(n_cv_after_q1, 2L)
	expect_identical(n_gb_after_q1, n_gb_before_q1)
	expect_identical(length(cv_calls), 2L)
	for (cl in cv_calls) {
		expect_true(cl$has_eps)
		expect_identical(cl$eps, 1e-5)
		expect_true(cl$has_max_iter)
		expect_identical(cl$max.iter, 1000000L)
	}

	# At least the two BIC routes (plus any nested CV gBridge calls intercepted
	# by the binding and short convergence-trial calls) before the four direct
	# `.fit_bridge_with_lambda_path()` combinations.
	expect_gte(n_gb_before_direct, 2L)
	expect_identical(length(gb_calls) - n_gb_before_direct, 4L)
	is_trial_vec <- vapply(gb_calls, function(cl) cl$is_trial, logical(1L))
	expect_gte(sum(!is_trial_vec), 6L)
	for (cl in gb_calls) {
		expect_true(cl$has_eps)
		expect_identical(cl$eps, 1e-5)
		expect_true(cl$has_max_iter)
		if (cl$is_trial) {
			expect_identical(
				cl$max.iter,
				fetwfe:::.bridge_trial_max_iter(cl$nrow_X, cl$ncol_X)
			)
		} else {
			expect_identical(cl$max.iter, 1000000L)
		}
	}

	direct_rec <- gb_calls[(n_gb_before_direct + 1L):length(gb_calls)]
	for (rec in direct_rec) {
		expect_true(rec$has_nlambda)
		expect_identical(rec$nlambda, 5L)
	}
	expect_false(direct_rec[[1L]]$has_lambda_max)
	expect_false(direct_rec[[1L]]$has_lambda_min)
	expect_true(direct_rec[[2L]]$has_lambda_max)
	expect_identical(direct_rec[[2L]]$lambda.max, 1.5)
	expect_false(direct_rec[[2L]]$has_lambda_min)
	expect_false(direct_rec[[3L]]$has_lambda_max)
	expect_true(direct_rec[[3L]]$has_lambda_min)
	expect_identical(direct_rec[[3L]]$lambda.min, 0.05)
	expect_true(direct_rec[[4L]]$has_lambda_max)
	expect_identical(direct_rec[[4L]]$lambda.max, 1.5)
	expect_true(direct_rec[[4L]]$has_lambda_min)
	expect_identical(direct_rec[[4L]]$lambda.min, 0.05)
})

test_that("truncated grpreg bridge penalty paths warn on both BIC and CV routes (#525)", {
	coefs <- genCoefs(
		G = 2L,
		T = 4L,
		d = 0L,
		density = 0.5,
		eff_size = 1.5,
		seed = 525L
	)
	sim <- simulateData(
		coefs,
		N = 40L,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 525L
	)
	fit_ref <- fetwfeWithSimulatedData(sim, lambda_selection = "bic")
	X_s <- fetwfe:::my_scale(fit_ref$internal$X_final)
	y_s <- fit_ref$internal$y_final

	# Lower `.BRIDGE_MAX_ITER` so grpreg hits the cumulative path budget partway
	# through the penalty grid (after converging on the first penalty).
	capture_warn <- function(expr) {
		msgs <- character()
		val <- withCallingHandlers(
			expr,
			warning = function(w) {
				msgs <<- c(msgs, conditionMessage(w))
				invokeRestart("muffleWarning")
			}
		)
		list(value = val, warnings = msgs)
	}

	testthat::with_mocked_bindings(
		.BRIDGE_MAX_ITER = 150L,
		.package = "fetwfe",
		{
			out_bic <- capture_warn(
				fetwfe:::.fit_bridge_with_lambda_path(
					X_final_scaled = X_s,
					y_final = y_s,
					q = 0.5,
					lambda.max = NA_real_,
					lambda.min = NA_real_,
					nlambda = 50L,
					verbose = FALSE
				)
			)
			n_bic <- length(out_bic$value$fit$lambda)
			expect_gt(n_bic, 0L)
			expect_lt(n_bic, 50L)
			expect_length(out_bic$warnings, 1L)
			expect_match(
				out_bic$warnings,
				sprintf(
					"grpreg::gBridge() truncated the penalty path to %d of %d penalties after reaching the iteration limit (%d)",
					n_bic,
					50L,
					150L
				),
				fixed = TRUE
			)

			out_cv <- capture_warn(
				fetwfe:::.cv_grpreg_label_free(
					X = X_s,
					y = y_s,
					N = fit_ref$N,
					T = fit_ref$T,
					gamma = 0.5,
					cv_folds = 3L,
					cv_seed = 1L
				)
			)
			n_cv <- length(out_cv$value$lambda)
			expect_gt(n_cv, 0L)
			expect_lt(n_cv, 100L)
			expect_length(out_cv$warnings, 1L)
			expect_match(
				out_cv$warnings,
				sprintf(
					"grpreg::cv.grpreg() truncated the penalty path to %d of 100 penalties after reaching the iteration limit (%d)",
					n_cv,
					150L
				),
				fixed = TRUE
			)
		}
	)
})
