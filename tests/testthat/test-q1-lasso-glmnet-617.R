# Tests for #617: exact q = 1 lasso via glmnet (fetwfe, betwfe, and
# .fit_q1_nuisance), endpoint-order-independent .lambda_path_diagnostics(),
# C7 non-monotonicity tolerance, and q < 1 grpreg non-regression.

.q617_reproducer_sim <- function() {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 1,
		density = 0.5,
		eff_size = 1,
		seed = 602
	)
	simulateData(
		coefs,
		N = 90,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 602
	)
}

# Compute exact lasso KKT violations in units of lambda on the 1/n-standardized
# design corresponding to the objective (1/(2n)) ||yc - Xs * b||^2 + lam ||b||_1.
.q617_kkt_metrics <- function(X, y, beta_unscaled, lambda_orig) {
	n <- nrow(X)
	X_sc <- fetwfe:::my_scale(X)
	scale_scale <- attr(X_sc, "scaled:scale")
	Xc <- sweep(X_sc, 2L, colMeans(X_sc), "-")
	sds_n <- sqrt(colSums(Xc^2) / n)
	keep <- sds_n > 0
	Xs <- sweep(Xc[, keep, drop = FALSE], 2L, sds_n[keep], "/")
	yc <- y - mean(y)

	# Map unscaled slopes -> X_sc slopes -> 1/n-standardized slopes.
	b_std <- (beta_unscaled * scale_scale)[keep] * sds_n[keep]
	g <- drop(crossprod(Xs, yc - Xs %*% b_std)) / n
	nz <- b_std != 0
	zero_viol <- if (any(!nz)) {
		max(pmax(abs(g[!nz]) - lambda_orig, 0)) / lambda_orig
	} else {
		0
	}
	nz_viol <- if (any(nz)) {
		max(abs(g[nz] - lambda_orig * sign(b_std[nz]))) / lambda_orig
	} else {
		0
	}
	list(
		zero_viol = zero_viol,
		nz_viol = nz_viol,
		max_viol = max(zero_viol, nz_viol)
	)
}

test_that("q = 1 fits satisfy exact lasso KKT conditions on #617 reproducer (CV & BIC)", {
	sim <- .q617_reproducer_sim()

	for (est in c("fetwfe", "betwfe")) {
		fn <- if (est == "fetwfe") {
			fetwfeWithSimulatedData
		} else {
			betwfeWithSimulatedData
		}
		for (sel in c("bic", "cv")) {
			extra <- if (sel == "cv") list(cv_seed = 617L) else list()
			fit <- do.call(
				fn,
				c(list(sim, q = 1, lambda_selection = sel), extra)
			)

			# Unscaled slopes in solver coordinates (theta_hat for fetwfe,
			# beta_hat for betwfe).
			slopes <- if (est == "fetwfe") {
				fit$internal$theta_hat[-1L]
			} else {
				fit$beta_hat
			}
			X_fin <- fit$internal$X_final
			y_fin <- fit$internal$y_final[seq_len(nrow(X_fin))]

			kkt <- .q617_kkt_metrics(X_fin, y_fin, slopes, fit$lambda_star)
			expect_lt(
				kkt$zero_viol,
				1e-3,
				label = paste(est, sel, "zero_viol")
			)
			expect_lt(
				kkt$max_viol,
				0.05,
				label = paste(est, sel, "max_viol")
			)

			# Default path endpoint diagnostics must not be swapped.
			expect_gte(fit$lambda.max, fit$lambda.min)
			expect_identical(as.integer(fit$lambda.max_model_size), 0L)
			expect_gt(fit$lambda.min_model_size, 0L)
		}
	}
})

test_that("q = 1 lasso path exhibits coefficient re-entry on #617 reproducer", {
	sim <- .q617_reproducer_sim()
	fit_ref <- fetwfeWithSimulatedData(sim, q = 1, lambda_selection = "bic")
	X_sc <- fetwfe:::my_scale(fit_ref$internal$X_final)
	y_sc <- fit_ref$internal$y_final /
		fetwfe:::.bridge_response_scale(fit_ref$sig_eps_sq)

	path <- fetwfe:::.fit_bridge_with_lambda_path(
		X_final_scaled = X_sc,
		y_final = y_sc,
		q = 1,
		lambda.max = NA_real_,
		lambda.min = NA_real_,
		nlambda = 100L,
		verbose = FALSE
	)$fit

	# Arrange columns by increasing lambda (smallest to largest) to check
	# whether any coefficient returns from zero as lambda grows.
	ord <- order(path$lambda)
	B <- path$beta[-1L, ord, drop = FALSE]
	reentries <- sum(apply(B, 1L, function(b) {
		z <- which(b == 0)
		length(z) > 0L && any(b[seq_along(b) > z[1L]] != 0)
	}))
	expect_gte(reentries, 1L)
})

test_that("C7 validator allows non-monotonic q = 1 lasso model sizes (seed = 1013)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 1,
		density = 0.8,
		eff_size = 2,
		seed = 1013
	)
	sim <- simulateData(
		coefs,
		N = 30,
		sig_eps_sq = 0.05,
		sig_eps_c_sq = 0.05,
		seed = 1013
	)
	fit <- expect_no_error(fetwfeWithSimulatedData(sim, q = 1))
	expect_no_error(fetwfe:::.validate_fetwfe(fit))
	# Non-vacuity: confirm this panel actually hits the non-monotonic regime.
	expect_gt(fit$lambda_star_model_size, fit$lambda.min_model_size)
})

test_that(".lambda_path_diagnostics handles both increasing and decreasing lambda grids", {
	# Synthetic increasing-lambda fit (gBridge convention: col 1 = min, col 3 = max).
	beta_inc <- rbind(
		"(Intercept)" = c(1, 1, 1),
		x1 = c(1, 1, 0),
		x2 = c(1, 0, 0),
		x3 = c(1, 0, 0)
	)
	fit_inc <- list(beta = beta_inc, lambda = c(0.1, 0.5, 2.0))
	d_inc <- fetwfe:::.lambda_path_diagnostics(fit_inc)
	expect_equal(d_inc$lambda.max, 2.0)
	expect_equal(d_inc$lambda.min, 0.1)
	expect_identical(as.integer(d_inc$lambda.max_model_size), 0L)
	expect_identical(as.integer(d_inc$lambda.min_model_size), 3L)

	# Reversed decreasing-lambda fit (glmnet convention: col 1 = max, col 3 = min).
	fit_dec <- list(
		beta = beta_inc[, 3:1, drop = FALSE],
		lambda = rev(fit_inc$lambda)
	)
	d_dec <- fetwfe:::.lambda_path_diagnostics(fit_dec)
	expect_equal(d_dec$lambda.max, 2.0)
	expect_equal(d_dec$lambda.min, 0.1)
	expect_identical(as.integer(d_dec$lambda.max_model_size), 0L)
	expect_identical(as.integer(d_dec$lambda.min_model_size), 3L)
})

test_that("direct unit tests for .glmnet_pad_x, .lasso_lambda_max, and .glmnet_to_path_fit", {
	set.seed(617L)
	X1 <- matrix(rnorm(30), ncol = 1L)
	pad1 <- fetwfe:::.glmnet_pad_x(X1)
	expect_identical(pad1$p_orig, 1L)
	expect_identical(ncol(pad1$X), 2L)
	expect_equal(pad1$X[, 1L], X1[, 1L])
	expect_equal(pad1$X[, 2L], rep(0, 30))

	X3 <- matrix(rnorm(90), ncol = 3L)
	pad3 <- fetwfe:::.glmnet_pad_x(X3)
	expect_identical(pad3$p_orig, 3L)
	expect_identical(pad3$X, X3)

	# .lasso_lambda_max matches glmnet(nlambda = 100)$lambda[1], handles
	# constant columns, and returns 0 on an all-constant matrix.
	y <- X3 %*% c(1.5, -0.5, 0) + rnorm(30, sd = 0.2)
	X3_with_const <- cbind(X3, const = 7)
	gn <- glmnet::glmnet(X3_with_const, y, alpha = 1, standardize = TRUE)
	expect_equal(
		fetwfe:::.lasso_lambda_max(X3_with_const, y),
		gn$lambda[1L],
		tolerance = 1e-12
	)
	expect_equal(
		fetwfe:::.lasso_lambda_max(matrix(5, nrow = 20, ncol = 3), y[1:20]),
		0
	)

	# .glmnet_to_path_fit strips padded rows and handles sentinel fallback.
	gn_pad <- glmnet::glmnet(pad1$X, y, alpha = 1, standardize = TRUE)
	adapted <- fetwfe:::.glmnet_to_path_fit(gn_pad, p_orig = 1L)
	expect_true(is.matrix(adapted$beta))
	expect_identical(nrow(adapted$beta), 2L)
	expect_identical(ncol(adapted$beta), length(gn_pad$lambda))
	expect_equal(unname(adapted$beta[1L, ]), as.numeric(gn_pad$a0))

	# Sentinel replacement when length(lambda) <= 2 and lambda[1] > 1e30.
	fake_gn <- list(
		a0 = c(0, 0),
		beta = Matrix::Matrix(0, nrow = 2L, ncol = 2L, sparse = TRUE),
		lambda = c(9.9e35, 0.01)
	)
	fixed_fit <- fetwfe:::.glmnet_to_path_fit(
		fake_gn,
		p_orig = 2L,
		lam_max_fallback = 0.42
	)
	expect_equal(fixed_fit$lambda, c(0.42, 0.01))
	# NULL fallback preserves an explicit user-supplied large lambda[1].
	kept_fit <- fetwfe:::.glmnet_to_path_fit(
		fake_gn,
		p_orig = 2L,
		lam_max_fallback = NULL
	)
	expect_equal(kept_fit$lambda, c(9.9e35, 0.01))
})

test_that(".fit_lasso_glmnet_path handles nlambda <= 2, lambda.min = 0, lambda.min >= 1, and 1-col X", {
	set.seed(6170L)
	X <- matrix(rnorm(120), nrow = 40, ncol = 3)
	y <- drop(X %*% c(1.2, -0.8, 0)) + rnorm(40, sd = 0.3)
	lmax_ref <- fetwfe:::.lasso_lambda_max(X, y)

	# Auto lambda.max with nlambda = 1L and 2L must not emit 1e36 sentinel.
	for (nl in c(1L, 2L)) {
		f_auto <- fetwfe:::.fit_lasso_glmnet_path(
			X,
			y,
			lambda.max = NA_real_,
			lambda.min = NA_real_,
			nlambda = nl
		)$fit
		expect_identical(length(f_auto$lambda), nl)
		expect_lt(max(f_auto$lambda), 1e10)
		expect_equal(f_auto$lambda[1L], lmax_ref, tolerance = 1e-8)
		expect_identical(sum(f_auto$beta[-1L, 1L] != 0), 0L)
	}

	# Explicit lambda.max with nlambda = 1L and 2L.
	for (nl in c(1L, 2L)) {
		f_exp <- fetwfe:::.fit_lasso_glmnet_path(
			X,
			y,
			lambda.max = 0.5,
			lambda.min = 0.1,
			nlambda = nl
		)$fit
		expect_identical(length(f_exp$lambda), nl)
		expect_equal(f_exp$lambda[1L], 0.5, tolerance = 1e-12)
		if (nl == 2L) {
			expect_equal(f_exp$lambda[2L], 0.05, tolerance = 1e-12)
		}
	}

	# lambda.min = 0 under both auto and explicit lambda.max ends at 0.
	f_zero_auto <- fetwfe:::.fit_lasso_glmnet_path(
		X,
		y,
		lambda.max = NA_real_,
		lambda.min = 0,
		nlambda = 10L
	)$fit
	expect_equal(min(f_zero_auto$lambda), 0)
	expect_lt(max(f_zero_auto$lambda), 1e10)

	f_zero_exp <- fetwfe:::.fit_lasso_glmnet_path(
		X,
		y,
		lambda.max = 0.5,
		lambda.min = 0,
		nlambda = 10L
	)$fit
	expect_equal(min(f_zero_exp$lambda), 0)
	expect_equal(max(f_zero_exp$lambda), 0.5)

	# lambda.min >= 1 emits the same clear error with or without lambda.max.
	for (lmax_val in c(NA_real_, 2.0)) {
		expect_error(
			fetwfe:::.fit_lasso_glmnet_path(
				X,
				y,
				lambda.max = lmax_val,
				lambda.min = 1.5,
				nlambda = 10L
			),
			"For q = 1 (lasso), lambda.min is the ratio of the smallest to largest penalty and must be in [0, 1)",
			fixed = TRUE
		)
	}

	# 1-column matrix works directly on .fit_lasso_glmnet_path().
	X1 <- X[, 1L, drop = FALSE]
	f1 <- fetwfe:::.fit_lasso_glmnet_path(
		X1,
		y,
		lambda.max = NA_real_,
		lambda.min = NA_real_,
		nlambda = 10L
	)$fit
	expect_identical(nrow(f1$beta), 2L)
	expect_true(all(is.finite(f1$beta)))
})

test_that(".cv_lasso_glmnet_label_free handles 1-col X, 2-fold & 3-fold CV, RNG preservation, and unit relabeling", {
	set.seed(6171L)
	N <- 20L
	T_ <- 3L
	X1 <- matrix(rnorm(N * T_), ncol = 1L)
	y <- 1.5 * X1[, 1L] + rnorm(N * T_, sd = 0.5)

	for (kf in c(2L, 3L)) {
		set.seed(111L)
		seed_before <- .Random.seed
		cv1 <- fetwfe:::.cv_lasso_glmnet_label_free(
			X1,
			y,
			N = N,
			T = T_,
			cv_folds = kf,
			cv_seed = 42L
		)
		expect_identical(.Random.seed, seed_before)
		expect_identical(nrow(cv1$fit$beta), 2L)
		expect_true(is.finite(cv1$lambda.min))
		expect_true(cv1$lambda.min %in% cv1$fit$lambda)

		# Distinct ambient RNG state must produce identical result.
		set.seed(999L)
		cv2 <- fetwfe:::.cv_lasso_glmnet_label_free(
			X1,
			y,
			N = N,
			T = T_,
			cv_folds = kf,
			cv_seed = 42L
		)
		expect_equal(cv2$lambda.min, cv1$lambda.min)
		expect_equal(cv2$fit$beta, cv1$fit$beta)
	}

	# Unit-relabeling invariance on 2-fold and 3-fold CV.
	X3 <- matrix(rnorm(N * T_ * 3L), nrow = N * T_, ncol = 3L)
	y3 <- drop(X3 %*% c(1, -0.5, 0)) + rnorm(N * T_, sd = 0.4)
	perm_units <- sample.int(N)
	perm_rows <- as.integer(outer(seq_len(T_), (perm_units - 1L) * T_, "+"))
	for (kf in c(2L, 3L)) {
		cv_orig <- fetwfe:::.cv_lasso_glmnet_label_free(
			X3,
			y3,
			N = N,
			T = T_,
			cv_folds = kf,
			cv_seed = 77L
		)
		cv_perm <- fetwfe:::.cv_lasso_glmnet_label_free(
			X3[perm_rows, , drop = FALSE],
			y3[perm_rows],
			N = N,
			T = T_,
			cv_folds = kf,
			cv_seed = 77L
		)
		expect_equal(cv_perm$lambda.min, cv_orig$lambda.min, tolerance = 1e-10)
	}

	# Small panel (< 3 observations per fold): must not emit cv.glmnet()'s
	# "Option grouped=FALSE enforced" warning.
	X_tiny <- matrix(rnorm(12L * 3L), nrow = 12L, ncol = 3L)
	y_tiny <- drop(X_tiny %*% c(1, -0.5, 0)) + rnorm(12L, sd = 0.2)
	cv_tiny <- expect_no_warning(fetwfe:::.cv_lasso_glmnet_label_free(
		X_tiny,
		y_tiny,
		N = 4L,
		T = 3L,
		cv_folds = 10L,
		cv_seed = 12L
	))
	expect_true(is.finite(cv_tiny$lambda.min))
})

test_that("mocked dispatch confirms q = 1 uses glmnet (incl. cv_folds = 2 & high-dim bootstrap) and q = 0.5 uses grpreg", {
	sim <- .q617_reproducer_sim()
	real_gn <- glmnet::glmnet
	real_cv_gn <- glmnet::cv.glmnet
	real_gb <- grpreg::gBridge
	real_cv_gr <- grpreg::cv.grpreg

	counts <- list(gn = 0L, cv_gn = 0L, gb = 0L, cv_gr = 0L)

	# Intercept both glmnet and grpreg across q = 1 (cv_folds = 2, cv_folds = 5,
	# BIC) and q = 0.5 (CV, BIC).
	with_mocked_bindings(
		glmnet = function(...) {
			counts$gn <<- counts$gn + 1L
			real_gn(...)
		},
		cv.glmnet = function(...) {
			counts$cv_gn <<- counts$cv_gn + 1L
			real_cv_gn(...)
		},
		.package = "glmnet",
		with_mocked_bindings(
			gBridge = function(...) {
				counts$gb <<- counts$gb + 1L
				real_gb(...)
			},
			cv.grpreg = function(...) {
				counts$cv_gr <<- counts$cv_gr + 1L
				real_cv_gr(...)
			},
			.package = "grpreg",
			{
				f2 <- fetwfeWithSimulatedData(sim, q = 1, cv_folds = 2L)
				b2 <- betwfeWithSimulatedData(sim, q = 1, cv_folds = 2L)
				expect_true(is.finite(f2$att_hat))
				expect_true(is.finite(b2$att_hat))
				expect_gt(counts$gn, 0L)
				expect_identical(counts$cv_gr, 0L)
				expect_identical(counts$gb, 0L)

				f5 <- fetwfeWithSimulatedData(sim, q = 1, cv_folds = 5L)
				b5 <- betwfeWithSimulatedData(sim, q = 1, cv_folds = 5L)
				expect_identical(counts$cv_gn, 2L)
				expect_identical(counts$cv_gr, 0L)

				fb <- fetwfeWithSimulatedData(
					sim,
					q = 1,
					lambda_selection = "bic"
				)
				expect_true(is.finite(fb$att_hat))
				expect_identical(counts$gb, 0L)

				# q = 0.5 must still route exclusively to grpreg.
				gn_before_05 <- counts$gn
				cv_gn_before_05 <- counts$cv_gn
				f05_cv <- fetwfeWithSimulatedData(sim, q = 0.5, cv_folds = 3L)
				f05_bic <- fetwfeWithSimulatedData(
					sim,
					q = 0.5,
					lambda_selection = "bic"
				)
				expect_true(is.finite(f05_cv$att_hat))
				expect_true(is.finite(f05_bic$att_hat))
				expect_identical(counts$gn, gn_before_05)
				expect_identical(counts$cv_gn, cv_gn_before_05)
				expect_identical(counts$cv_gr, 1L)
				expect_gte(counts$gb, 1L)
			}
		)
	)
})

test_that("q = 1 response-scale equivariance, gls = FALSE, add_ridge = TRUE, and cv_seed determinism", {
	sim <- .q617_reproducer_sim()

	# Response-scale equivariance (y * 100) on CV and BIC.
	sim100 <- sim
	sim100$pdata[[sim$response]] <- sim$pdata[[sim$response]] * 100
	sim100$sig_eps_sq <- sim$sig_eps_sq * 10000
	sim100$sig_eps_c_sq <- sim$sig_eps_c_sq * 10000
	for (sel in c("bic", "cv")) {
		extra <- if (sel == "cv") list(cv_seed = 617L) else list()
		f1 <- do.call(
			fetwfeWithSimulatedData,
			c(list(sim, q = 1, lambda_selection = sel), extra)
		)
		f100 <- do.call(
			fetwfeWithSimulatedData,
			c(list(sim100, q = 1, lambda_selection = sel), extra)
		)
		expect_equal(f100$att_hat, 100 * f1$att_hat, tolerance = 1e-6)
		expect_equal(f100$catt_hats, 100 * f1$catt_hats, tolerance = 1e-6)
		expect_equal(f100$lambda_star, 100 * f1$lambda_star, tolerance = 1e-6)
	}

	# gls = FALSE and add_ridge = TRUE at q = 1.
	f_gls_false <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		q = 1,
		gls = FALSE,
		cv_folds = 3L,
		cv_seed = 617L
	)
	expect_true(is.finite(f_gls_false$att_hat))
	expect_false(f_gls_false$calc_ses)

	f_ridge <- fetwfeWithSimulatedData(
		sim,
		q = 1,
		add_ridge = TRUE,
		cv_folds = 3L,
		cv_seed = 617L
	)
	expect_true(is.finite(f_ridge$att_hat))
	expect_false(f_ridge$calc_ses)

	# Determinism across distinct ambient RNG seeds + .Random.seed preservation.
	set.seed(111L)
	sb <- .Random.seed
	r1 <- fetwfeWithSimulatedData(sim, q = 1, cv_folds = 3L, cv_seed = 55L)
	expect_identical(.Random.seed, sb)
	set.seed(999L)
	r2 <- fetwfeWithSimulatedData(sim, q = 1, cv_folds = 3L, cv_seed = 55L)
	expect_equal(r2$att_hat, r1$att_hat)
	expect_equal(r2$lambda_star, r1$lambda_star)
})

test_that(".fit_q1_nuisance and high-dim simultaneousCIs(method = 'bootstrap') route to glmnet with exact lasso KKT", {
	coefs_hd <- genCoefs(
		G = 4,
		T = 6,
		d = 5,
		density = 0.3,
		eff_size = 1,
		seed = 101
	)
	sim_hd <- simulateData(
		coefs_hd,
		N = 20,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 101
	)
	fit_hd <- fetwfeWithSimulatedData(sim_hd, lambda_selection = "bic")
	X_hd <- fit_hd$internal$X_final
	y_hd <- fit_hd$internal$y_final
	expect_gte(ncol(X_hd), nrow(X_hd))

	# Determinism across distinct ambient RNG seeds + .Random.seed preservation.
	set.seed(111L)
	sb <- .Random.seed
	th1 <- fetwfe:::.fit_q1_nuisance(X_hd, y_hd, fit_hd$N, fit_hd$T)
	expect_identical(.Random.seed, sb)
	set.seed(999L)
	th2 <- fetwfe:::.fit_q1_nuisance(X_hd, y_hd, fit_hd$N, fit_hd$T)
	expect_equal(th2, th1)

	# Response-scale equivariance.
	th100 <- fetwfe:::.fit_q1_nuisance(X_hd, 100 * y_hd, fit_hd$N, fit_hd$T)
	expect_equal(th100, 100 * th1, tolerance = 1e-6)

	# Exact lasso KKT check at the CV-selected lambda of .fit_q1_nuisance().
	X_sc <- fetwfe:::my_scale(X_hd)
	resp_scale <- fetwfe:::.bridge_response_scale(y = y_hd)
	cv_seed <- fetwfe:::.clip_seed_to_int_max(
		as.numeric(fit_hd$N) * as.numeric(fit_hd$T)
	)
	cv_obj <- fetwfe:::.cv_lasso_glmnet_label_free(
		X_sc,
		y_hd / resp_scale,
		N = fit_hd$N,
		T = fit_hd$T,
		cv_folds = 10L,
		cv_seed = cv_seed
	)
	kkt_hd <- .q617_kkt_metrics(
		X_hd,
		y_hd,
		th1[-1L],
		cv_obj$lambda.min * resp_scale
	)
	expect_lt(kkt_hd$zero_viol, 1e-3)
	expect_lt(kkt_hd$max_viol, 0.05)

	# End-to-end high-dim simultaneousCIs(method = "bootstrap") routes its
	# nuisance through glmnet::cv.glmnet(), not grpreg::cv.grpreg().
	real_cv_gn <- glmnet::cv.glmnet
	real_cv_gr <- grpreg::cv.grpreg
	cv_gn_calls <- 0L
	cv_gr_calls <- 0L
	ci_hd <- with_mocked_bindings(
		cv.glmnet = function(...) {
			cv_gn_calls <<- cv_gn_calls + 1L
			real_cv_gn(...)
		},
		.package = "glmnet",
		with_mocked_bindings(
			cv.grpreg = function(...) {
				cv_gr_calls <<- cv_gr_calls + 1L
				real_cv_gr(...)
			},
			.package = "grpreg",
			simultaneousCIs(
				fit_hd,
				method = "bootstrap",
				B = 40L,
				seed = 617L,
				lambda_c = 0.5
			)
		)
	)
	expect_identical(cv_gn_calls, 1L)
	expect_identical(cv_gr_calls, 0L)
	expect_s3_class(ci_hd, "simultaneous_cis")
	expect_true(all(is.finite(ci_hd$table$estimate)))
})
