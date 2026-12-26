# Regression and unit tests for add_ridge = TRUE CV/grid consistency (#618),
# Eq. elastic.net.1 standardized-beta ridge basis and Zou-Hastie un-shrink
# alignment (#671), and fetwfe() theta_hat un-shrink parity (#612 item 7).

test_that(".gls_whiten_matrix() matches explicit Kronecker product and preserves 2D shape (#671)", {
	set.seed(6181)
	N <- 6L
	T_ <- 4L
	sig_eps_sq <- 1.5
	sig_eps_c_sq <- 0.8
	M <- matrix(rnorm(N * T_ * 3L), nrow = N * T_, ncol = 3L)

	J_T <- matrix(1 / T_, nrow = T_, ncol = T_)
	A_ref <- (diag(T_) - J_T) +
		sqrt(sig_eps_sq / (sig_eps_sq + T_ * sig_eps_c_sq)) * J_T
	K_ref <- kronecker(diag(N), A_ref)

	got <- fetwfe:::.gls_whiten_matrix(
		M,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		N = N,
		T = T_
	)
	expect_true(is.matrix(got))
	expect_identical(dim(got), dim(M))
	expect_equal(got, K_ref %*% M, tolerance = 1e-12)

	# sig_eps_c_sq = 0 collapses A to the identity.
	got_id <- fetwfe:::.gls_whiten_matrix(
		M,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = 0,
		N = N,
		T = T_
	)
	expect_equal(got_id, M, tolerance = 1e-12)

	# 1-column matrix keeps its 2D shape.
	M1 <- M[, 1L, drop = FALSE]
	got1 <- fetwfe:::.gls_whiten_matrix(
		M1,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		N = N,
		T = T_
	)
	expect_true(is.matrix(got1))
	expect_identical(dim(got1), c(N * T_, 1L))
	expect_equal(got1, K_ref %*% M1, tolerance = 1e-12)
})

test_that(".ridge_unshrink_factor() aligns with my_scale() unit-variance columns (#671)", {
	expect_identical(fetwfe:::.ridge_unshrink_factor(FALSE, 1e-4, 50L, 5L), 1)
	expect_identical(
		fetwfe:::.ridge_unshrink_factor(TRUE, NA_real_, 50L, 5L),
		1
	)
	lr <- 1e-3
	expect_equal(
		fetwfe:::.ridge_unshrink_factor(TRUE, lr, 30L, 4L),
		1 + lr / (30 * 4 - 1),
		tolerance = 1e-12
	)
})

test_that(".bridge_lambda_grid() and .ridge_penalty_scale() match grpreg conventions (#618)", {
	expect_equal(
		fetwfe:::.ridge_penalty_scale(100, 125, 0.5),
		(100 / 125)^0.75,
		tolerance = 1e-12
	)
	expect_equal(
		fetwfe:::.ridge_penalty_scale(100, 125, 1),
		sqrt(100 / 125),
		tolerance = 1e-12
	)

	set.seed(6182)
	cases <- list(
		list(n = 80L, p = 15L, g = 0.5, lmax = NA, lmin = NA),
		list(n = 30L, p = 30L, g = 0.5, lmax = NA, lmin = NA),
		list(n = 25L, p = 40L, g = 0.7, lmax = NA, lmin = NA),
		list(n = 60L, p = 10L, g = 0.5, lmax = NA, lmin = 0),
		list(n = 60L, p = 10L, g = 0.5, lmax = 0.4, lmin = 0.02)
	)
	for (cs in cases) {
		X <- matrix(rnorm(cs$n * cs$p), cs$n, cs$p)
		y <- rnorm(cs$n)
		gargs <- list(X = X, y = y, gamma = cs$g, eps = 1e-5, max.iter = 1e5)
		if (!is.na(cs$lmax)) {
			gargs$lambda.max <- cs$lmax
		}
		if (!is.na(cs$lmin)) {
			gargs$lambda.min <- cs$lmin
		}
		fit <- do.call(grpreg::gBridge, gargs)
		ours <- fetwfe:::.bridge_lambda_grid(
			X,
			y,
			gamma = cs$g,
			nlambda = 100L,
			lambda.max = cs$lmax,
			lambda.min = cs$lmin
		)
		k <- length(fit$lambda)
		expect_equal(ours[seq_len(k)], fit$lambda, tolerance = 1e-12)
	}

	# nlambda = 1L endpoint contract.
	X1 <- matrix(rnorm(40L * 5L), 40L, 5L)
	y1 <- rnorm(40L)
	expect_identical(
		fetwfe:::.bridge_lambda_grid(
			X1,
			y1,
			gamma = 0.5,
			nlambda = 1L,
			lambda.min = 0
		),
		0
	)
	lmax1 <- fetwfe:::.lasso_lambda_max(X1, y1) * (0.35^0.5) / 0.5
	expect_equal(
		fetwfe:::.bridge_lambda_grid(
			X1,
			y1,
			gamma = 0.5,
			nlambda = 1L,
			lambda.min = 0.01
		),
		lmax1,
		tolerance = 1e-12
	)
})

test_that(".fit_augmented_path_centered() handles constant, tiny-varying, 1-col, and intercept restoration (#618)", {
	set.seed(6183)
	n <- 30L
	x1 <- rnorm(n)
	x2 <- rnorm(n)
	x_zero <- rep(0, n)
	x_const_nz <- rep(-0.17320508075688772, n)
	X_real <- cbind(x1, x2, x_zero, x_const_nz)
	y_real <- 3.5 + 1.5 * x1 - 0.8 * x2 + rnorm(n, sd = 0.2)

	# Non-diagonal lower-triangular ridge coupling active and constant columns.
	M <- matrix(0, 4L, 4L)
	M[lower.tri(M, diag = TRUE)] <- 1
	X_ridge <- sqrt(1e-5) * M

	for (qval in c(0.5, 1)) {
		lam <- if (qval == 1) {
			fetwfe:::.lasso_lambda_grid(
				fetwfe:::.lasso_lambda_max(X_real, y_real) * (1 + 1e-12),
				0.001,
				20L,
				FALSE
			)
		} else {
			fetwfe:::.bridge_lambda_grid(
				X_real,
				y_real,
				gamma = qval,
				nlambda = 20L
			)
		}
		fit <- fetwfe:::.fit_augmented_path_centered(
			X_real = X_real,
			y_real = y_real,
			X_ridge = X_ridge,
			q = qval,
			lam_real = lam
		)
		# Both all-zero and nonzero constant columns receive exact zero slopes.
		expect_identical(max(abs(fit$beta[4L:5L, , drop = FALSE])), 0)
		# Restored intercept matches mu_y - mu_x' b on uncentered (X_real, y_real).
		expected_a0 <- mean(y_real) -
			as.numeric(crossprod(
				colMeans(X_real),
				fit$beta[-1L, , drop = FALSE]
			))
		expect_equal(as.numeric(fit$beta[1L, ]), expected_a0, tolerance = 1e-12)
	}

	# Small-magnitude genuinely varying column (1e-14 * z) must NOT be zeroed
	# by the scale-invariant constant-column check.
	z_tiny <- 1e-14 * rnorm(n)
	X_tiny <- cbind(z_tiny, rnorm(n))
	y_tiny <- 2.0 * (z_tiny / sd(z_tiny)) + rnorm(n, sd = 0.05)
	lam_tiny <- fetwfe:::.lasso_lambda_grid(
		fetwfe:::.lasso_lambda_max(X_tiny, y_tiny) * (1 + 1e-12),
		0.001,
		15L,
		FALSE
	)
	fit_tiny <- fetwfe:::.fit_augmented_path_centered(
		X_real = X_tiny,
		y_real = y_tiny,
		X_ridge = diag(c(1e-18, 1e-3)),
		q = 1,
		lam_real = lam_tiny
	)
	expect_gt(max(abs(fit_tiny$beta[2L, ])), 0)

	# 1-column matrix works cleanly for both q = 0.5 and q = 1.
	X1 <- matrix(rnorm(n), ncol = 1L)
	y1 <- 1.2 * X1[, 1L] + rnorm(n, sd = 0.2)
	X1_ridge <- matrix(sqrt(1e-5), nrow = 1L, ncol = 1L)
	for (qval in c(0.5, 1)) {
		lam1 <- if (qval == 1) {
			fetwfe:::.lasso_lambda_grid(
				fetwfe:::.lasso_lambda_max(X1, y1) * (1 + 1e-12),
				0.001,
				10L,
				FALSE
			)
		} else {
			fetwfe:::.bridge_lambda_grid(X1, y1, gamma = qval, nlambda = 10L)
		}
		f1 <- fetwfe:::.fit_augmented_path_centered(
			X_real = X1,
			y_real = y1,
			X_ridge = X1_ridge,
			q = qval,
			lam_real = lam1
		)
		expect_identical(nrow(f1$beta), 2L)
		expect_gt(max(abs(f1$beta[2L, ])), 0)
	}
})

test_that(".cv_augmented_label_free() handles q = 0.5/1, 2-fold CV, lambda_min_ratio, RNG, and constant folds (#618)", {
	set.seed(6184)
	N <- 12L
	T_ <- 3L
	p <- 4L
	X_real <- matrix(rnorm(N * T_ * p), nrow = N * T_, ncol = p)
	y_real <- 2.0 + X_real %*% c(1.2, -0.8, 0, 0) + rnorm(N * T_, sd = 0.3)
	X_ridge <- sqrt(1e-5) * diag(p)

	for (qval in c(0.5, 1)) {
		for (kf in c(2L, 5L)) {
			set.seed(111L)
			sb <- .Random.seed
			r1 <- fetwfe:::.cv_augmented_label_free(
				X_real = X_real,
				y_real = as.numeric(y_real),
				X_ridge = X_ridge,
				N = N,
				T = T_,
				gamma = qval,
				cv_folds = kf,
				cv_seed = 42L
			)
			expect_identical(.Random.seed, sb)
			set.seed(999L)
			r2 <- fetwfe:::.cv_augmented_label_free(
				X_real = X_real,
				y_real = as.numeric(y_real),
				X_ridge = X_ridge,
				N = N,
				T = T_,
				gamma = qval,
				cv_folds = kf,
				cv_seed = 42L
			)
			expect_equal(r2$lambda.min, r1$lambda.min, tolerance = 1e-12)
			expect_equal(r2$fit$beta, r1$fit$beta, tolerance = 1e-12)
		}
	}

	# lambda_min_ratio forwarding when gamma == 1.
	r_cap <- fetwfe:::.cv_augmented_label_free(
		X_real = X_real,
		y_real = as.numeric(y_real),
		X_ridge = X_ridge,
		N = N,
		T = T_,
		gamma = 1,
		cv_folds = 3L,
		cv_seed = 42L,
		lambda_min_ratio = 0.05
	)
	expect_equal(
		min(r_cap$lambda) / max(r_cap$lambda),
		0.05,
		tolerance = 1e-10
	)

	# Constant response for gamma = 1 returns null path cleanly.
	r_null <- fetwfe:::.cv_augmented_label_free(
		X_real = X_real,
		y_real = rep(5, N * T_),
		X_ridge = X_ridge,
		N = N,
		T = T_,
		gamma = 1,
		cv_folds = 3L,
		cv_seed = 42L
	)
	expect_identical(max(abs(r_null$fit$beta[-1L, ])), 0)
	expect_equal(unname(r_null$fit$beta[1L, 1L]), 5, tolerance = 1e-12)
})

test_that("add_ridge = TRUE keeps real-row lambda.max and close CV/BIC fits for fetwfe and betwfe (#618)", {
	cc <- genCoefs(G = 3, T = 5, d = 1, density = 0.5, eff_size = 1, seed = 601)
	sm <- simulateData(
		cc,
		N = 90,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 601
	)

	for (fn in list(fetwfeWithSimulatedData, betwfeWithSimulatedData)) {
		for (qval in c(0.5, 1)) {
			for (sel in c("cv", "bic")) {
				f0 <- fn(
					sm,
					q = qval,
					lambda_selection = sel,
					add_ridge = FALSE
				)
				f1 <- fn(sm, q = qval, lambda_selection = sel, add_ridge = TRUE)
				expect_equal(f1$lambda.max, f0$lambda.max, tolerance = 1e-10)
				expect_equal(f1$lambda.min, f0$lambda.min, tolerance = 1e-10)
				expect_equal(f1$lambda_star, f0$lambda_star, tolerance = 1e-10)
				expect_lt(abs(f1$att_hat - f0$att_hat) / abs(f0$att_hat), 1e-4)
			}
		}
	}

	# 2-fold CV and ambient RNG determinism with add_ridge = TRUE.
	set.seed(111L)
	sb <- .Random.seed
	f2_a <- fetwfeWithSimulatedData(
		sm,
		q = 0.5,
		cv_folds = 2L,
		cv_seed = 77L,
		add_ridge = TRUE
	)
	expect_identical(.Random.seed, sb)
	set.seed(999L)
	f2_b <- fetwfeWithSimulatedData(
		sm,
		q = 0.5,
		cv_folds = 2L,
		cv_seed = 77L,
		add_ridge = TRUE
	)
	expect_equal(f2_b$att_hat, f2_a$att_hat, tolerance = 1e-10)

	# BIC grid options: lambda.min = 0, nlambda = 1L, and user lambda.max/lambda.min.
	for (qval in c(0.5, 1)) {
		f_zero <- fetwfeWithSimulatedData(
			sm,
			q = qval,
			lambda_selection = "bic",
			lambda.min = 0,
			nlambda = 15L,
			add_ridge = TRUE
		)
		expect_equal(f_zero$lambda.min, 0, tolerance = 1e-12)
		f_one <- fetwfeWithSimulatedData(
			sm,
			q = qval,
			lambda_selection = "bic",
			nlambda = 1L,
			add_ridge = TRUE
		)
		expect_equal(f_one$lambda.min, f_one$lambda.max, tolerance = 1e-12)
		f_user <- fetwfeWithSimulatedData(
			sm,
			q = qval,
			lambda_selection = "bic",
			lambda.max = 0.8,
			lambda.min = 0.05,
			nlambda = 20L,
			add_ridge = TRUE
		)
		expect_equal(f_user$lambda.max, 0.8, tolerance = 1e-10)
		expect_equal(f_user$lambda.min, 0.8 * 0.05, tolerance = 1e-10)
	}

	# Unit relabeling invariance on CV with add_ridge = TRUE.
	sm_rel <- sm
	u_orig <- unique(sm$pdata[[sm$unit_var]])
	u_map <- stats::setNames(sprintf("z_%03d", rev(seq_along(u_orig))), u_orig)
	sm_rel$pdata[[sm$unit_var]] <- unname(u_map[as.character(
		sm$pdata[[sm$unit_var]]
	)])
	f_orig <- fetwfeWithSimulatedData(
		sm,
		q = 1,
		cv_seed = 55L,
		add_ridge = TRUE
	)
	f_rel <- fetwfeWithSimulatedData(
		sm_rel,
		q = 1,
		cv_seed = 55L,
		add_ridge = TRUE
	)
	expect_equal(f_rel$att_hat, f_orig$att_hat, tolerance = 1e-10)
})

test_that("divorce CV with add_ridge = TRUE stays close to add_ridge = FALSE (#618)", {
	skip_if_not_installed("bacondecomp")
	env <- new.env(parent = emptyenv())
	data("divorce", package = "bacondecomp", envir = env)
	dv <- env$divorce[env$divorce$sex == 2, ]

	run_dv <- function(add_ridge) {
		suppressWarnings(fetwfe(
			pdata = dv,
			time_var = "year",
			unit_var = "st",
			treatment = "changed",
			covs = c("murderrate", "lnpersinc", "afdcrolls"),
			response = "suiciderate_elast_jag",
			q = 0.5,
			cv_folds = 5L,
			sig_eps_sq = 0.0344,
			sig_eps_c_sq = 0.1507,
			add_ridge = add_ridge
		))
	}
	f0 <- run_dv(FALSE)
	f1 <- run_dv(TRUE)
	expect_equal(f1$lambda.max, f0$lambda.max, tolerance = 1e-10)
	expect_equal(f1$lambda_star, f0$lambda_star, tolerance = 1e-10)
	expect_lte(abs(f1$lambda_star_model_size - f0$lambda_star_model_size), 2L)
	expect_lt(abs(f1$att_hat - f0$att_hat), 1e-3)
})

test_that("add_ridge = TRUE handles p >= NT grid defaults, collinearity, and 1-unit-cohort q = 1 folds (#618)", {
	# High-dimensional p >= NT with supplied variances: grid ratio uses n_real.
	cc_hd <- genCoefs(
		G = 3,
		T = 5,
		d = 5,
		density = 0.2,
		eff_size = 1,
		seed = 6185
	)
	sm_hd <- simulateData(
		cc_hd,
		N = 18,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 6185
	)
	for (fn in list(fetwfeWithSimulatedData, betwfeWithSimulatedData)) {
		for (qval in c(0.5, 1)) {
			expected_ratio <- if (qval == 1) 0.01 else 0.05
			fit_bic <- fn(
				sm_hd,
				q = qval,
				lambda_selection = "bic",
				add_ridge = TRUE
			)
			expect_gte(fit_bic$p, fit_bic$N * fit_bic$T)
			expect_equal(
				fit_bic$lambda.min / fit_bic$lambda.max,
				expected_ratio,
				tolerance = 1e-10
			)
		}
	}

	# Rank-deficient design (duplicated covariate) succeeds with add_ridge = TRUE.
	cc_col <- genCoefs(
		G = 2,
		T = 4,
		d = 1,
		density = 0.5,
		eff_size = 1,
		seed = 6186
	)
	sm_col <- simulateData(
		cc_col,
		N = 30,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 6186
	)
	pd_col <- sm_col$pdata
	pd_col$dup_cov <- pd_col[[sm_col$covs[1L]]] * 2
	fit_col <- fetwfe(
		pdata = pd_col,
		time_var = sm_col$time_var,
		unit_var = sm_col$unit_var,
		treatment = sm_col$treatment,
		response = sm_col$response,
		covs = c(sm_col$covs, "dup_cov"),
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		q = 1,
		add_ridge = TRUE
	)
	expect_true(is.finite(fit_col$att_hat))

	# 1-unit-cohort panel with sig_eps_c_sq = 0 at q = 1 (nonzero constant
	# fold columns when the single treated unit lands in a held-out fold).
	set.seed(6187)
	N_1u <- 12L
	T_1u <- 3L
	pd_1u <- data.frame(
		unit = rep(paste0("u", seq_len(N_1u)), each = T_1u),
		time = rep(seq_len(T_1u), times = N_1u),
		treat = 0L,
		x1 = rep(rnorm(N_1u), each = T_1u)
	)
	pd_1u$treat[pd_1u$unit == "u1" & pd_1u$time >= 2L] <- 1L
	pd_1u$treat[pd_1u$unit %in% paste0("u", 2:5) & pd_1u$time >= 3L] <- 1L
	pd_1u$y <- 1.5 * pd_1u$treat + 0.5 * pd_1u$x1 + rnorm(nrow(pd_1u), sd = 0.3)
	f0_1u <- fetwfe(
		pdata = pd_1u,
		time_var = "time",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		covs = "x1",
		sig_eps_sq = 0.09,
		sig_eps_c_sq = 0,
		q = 1,
		cv_folds = 3L,
		add_ridge = FALSE
	)
	f1_1u <- fetwfe(
		pdata = pd_1u,
		time_var = "time",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		covs = "x1",
		sig_eps_sq = 0.09,
		sig_eps_c_sq = 0,
		q = 1,
		cv_folds = 3L,
		add_ridge = TRUE
	)
	expect_equal(f1_1u$att_hat, f0_1u$att_hat, tolerance = 1e-4)
})

test_that("standardized-beta ridge basis preserves covariate-unit invariance across fusion structures (#671)", {
	cc <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 1.5,
		seed = 6188
	)
	sm <- simulateData(
		cc,
		N = 60,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 6188
	)
	sm_sc <- sm
	sm_sc$pdata[[sm$covs[1L]]] <- sm_sc$pdata[[sm$covs[1L]]] * 1000
	sm_sc$pdata[[sm$covs[2L]]] <- sm_sc$pdata[[sm$covs[2L]]] * 0.001

	# Built-in cohort and event_study fusion structures.
	for (fs in c("cohort", "event_study")) {
		f1 <- fetwfeWithSimulatedData(
			sm,
			q = 0.5,
			lambda_selection = "bic",
			add_ridge = TRUE,
			fusion_structure = fs
		)
		f2 <- fetwfeWithSimulatedData(
			sm_sc,
			q = 0.5,
			lambda_selection = "bic",
			add_ridge = TRUE,
			fusion_structure = fs
		)
		expect_equal(f2$att_hat, f1$att_hat, tolerance = 1e-8)
		expect_equal(f2$catt_hats, f1$catt_hats, tolerance = 1e-8)
	}

	# Custom user fusion_matrix.
	nt <- fetwfe:::getNumTreats(3L, 5L)
	D_user <- diag(nt)
	for (j in 2:nt) {
		D_user[j, j - 1L] <- -0.5
	}
	fu1 <- fetwfeWithSimulatedData(
		sm,
		q = 0.5,
		lambda_selection = "bic",
		add_ridge = TRUE,
		fusion_matrix = D_user
	)
	fu2 <- fetwfeWithSimulatedData(
		sm_sc,
		q = 0.5,
		lambda_selection = "bic",
		add_ridge = TRUE,
		fusion_matrix = D_user
	)
	expect_equal(fu2$att_hat, fu1$att_hat, tolerance = 1e-8)
})

test_that("aligned 1 + lambda_ridge / (NT - 1) removes OLS overshoot and applies on betwfe early exit (#671)", {
	cc <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 1, seed = 1)
	sm <- simulateData(
		cc,
		N = 60,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 1
	)

	for (fn in list(etwfeWithSimulatedData, twfeCovsWithSimulatedData)) {
		e0 <- fn(sm, add_ridge = FALSE)
		e1 <- fn(sm, add_ridge = TRUE)
		lr <- 1e-5 * sqrt(e0$p / (e0$N * e0$T))
		unshrink <- 1 + lr / (e0$N * e0$T - 1)
		att_naive <- e1$att_hat / unshrink
		att_old_unshrink <- att_naive * (1 + lr)
		# Aligned 1 + lr / (NT - 1) avoids the old O(lr) overshoot relative to OLS.
		expect_lt(
			abs(e1$att_hat - e0$att_hat),
			0.25 * abs(att_old_unshrink - e0$att_hat)
		)
	}

	# betwfe() zero-treatment-selection early exit on a small-NT panel where
	# lr / (NT - 1) > 1.5e-8.
	cc_sm <- genCoefs(
		G = 2,
		T = 4,
		d = 1,
		density = 0.5,
		eff_size = 0,
		seed = 6189
	)
	sm_sm <- simulateData(
		cc_sm,
		N = 30,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 6189
	)
	# Drive strong covariate signal so nuisance features are selected while
	# treatment effects remain 0 (hitting the zero-treatment early exit).
	sm_sm$pdata[[sm_sm$response]] <- 8 *
		sm_sm$pdata[[sm_sm$covs[1L]]] +
		0.1 * sm_sm$pdata[[sm_sm$response]]
	orig_bic <- fetwfe:::getBetaBIC
	cap_be <- NULL
	fit_be <- testthat::with_mocked_bindings(
		getBetaBIC = function(...) {
			out <- orig_bic(...)
			cap_be <<- out
			out
		},
		.package = "fetwfe",
		betwfeWithSimulatedData(
			sm_sm,
			q = 1,
			lambda_selection = "bic",
			lambda.min = 0.1,
			nlambda = 10L,
			add_ridge = TRUE
		)
	)
	expect_true(any(fit_be$beta_hat != 0))
	expect_true(all(fit_be$beta_hat[fit_be$treat_inds] == 0))
	lr_be <- 1e-5 * sqrt(fit_be$p / (fit_be$N * fit_be$T))
	unshrink_be <- 1 + lr_be / (fit_be$N * fit_be$T - 1)
	raw_slopes <- cap_be$theta_hat[-1L] * sqrt(fit_be$sig_eps_sq)
	expect_equal(
		unname(fit_be$beta_hat),
		unname(raw_slopes * unshrink_be),
		tolerance = 1e-12
	)
})

test_that("fetwfe(add_ridge = TRUE) preserves theta_hat / beta_hat parity on main path, early exit, and downstream methods (#612)", {
	# Small-NT panel so lr / (NT - 1) exceeds default edition-3 tolerance.
	cc <- genCoefs(
		G = 2,
		T = 4,
		d = 1,
		density = 0.8,
		eff_size = 2,
		seed = 6190
	)
	sm <- simulateData(
		cc,
		N = 30,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 6190
	)
	fit <- fetwfeWithSimulatedData(
		sm,
		q = 0.5,
		lambda_selection = "bic",
		add_ridge = TRUE
	)
	expect_gt(fit$lambda_star_model_size, 0L)
	expect_true(any(fit$beta_hat[fit$treat_inds] != 0))

	first_inds <- fetwfe:::getFirstInds(fit$G, fit$T)
	num_treats <- length(fit$treat_inds)
	beta_from_theta <- fetwfe:::untransformCoefImproved(
		beta_hat_mod = fit$internal$theta_hat[-1L],
		first_inds = first_inds,
		T = fit$T,
		G = fit$G,
		p = fit$p,
		d = fit$d,
		num_treats = num_treats
	)
	expect_equal(
		unname(beta_from_theta),
		unname(fit$beta_hat),
		tolerance = 1e-12
	)

	# Verify t(psi_g) %*% theta_hat_treat_sel == cohort_tes[g] at 1e-12.
	theta_slopes <- fit$internal$theta_hat[-1L]
	sel_treat_inds_shifted <- which(theta_slopes[fit$treat_inds] != 0)
	theta_sel <- theta_slopes[fit$treat_inds][sel_treat_inds_shifted]
	d_inv_treat <- fetwfe:::genInvTwoWayFusionTransformMat(
		n_vars = num_treats,
		first_inds = first_inds,
		G = fit$G
	)
	d_inv_sel <- d_inv_treat[, sel_treat_inds_shifted, drop = FALSE]
	for (g in seq_len(fit$G)) {
		inds_g <- fetwfe:::.cohort_block_inds(g, fit$G, first_inds, num_treats)
		psi_g <- colMeans(d_inv_sel[inds_g, , drop = FALSE])
		expect_equal(
			sum(psi_g * theta_sel),
			unname(fit$catt_hats[g]),
			tolerance = 1e-12
		)
	}

	# Downstream methods: eventStudy(), cohortTimeATTs(), simultaneousCIs(), augment().
	es <- eventStudy(fit)
	expect_equal(
		es$estimate[1L],
		sum(fit$cohort_probs * fit$beta_hat[fit$treat_inds][first_inds]),
		tolerance = 1e-12
	)
	# Verify eventStudy() SEs use theta_hat consistent with beta_hat (not pre-un-shrink).
	D_inv_full <- fetwfe:::genFullInvFusionTransformMat(
		first_inds = first_inds,
		T = fit$T,
		G = fit$G,
		d = fit$d,
		num_treats = num_treats
	)
	fit_beta_theta <- fit
	fit_beta_theta$internal$theta_hat[-1L] <- as.numeric(solve(
		D_inv_full,
		fit$beta_hat
	))
	es_from_beta <- eventStudy(fit_beta_theta)
	expect_equal(es$se, es_from_beta$se, tolerance = 1e-12)
	cta <- cohortTimeATTs(fit)
	expect_equal(
		unname(cta$estimate),
		unname(fit$beta_hat[fit$treat_inds]),
		tolerance = 1e-12
	)
	sci_es <- simultaneousCIs(fit, method = "analytic")
	expect_equal(
		unname(sci_es$ci$estimate),
		unname(es$estimate),
		tolerance = 1e-12
	)
	sci_catt <- simultaneousCIs(fit, family = "cohort", method = "analytic")
	expect_equal(
		unname(sci_catt$ci$estimate),
		unname(fit$catt_hats),
		tolerance = 1e-12
	)
	aug <- generics::augment(fit, data = sm$pdata)
	expect_identical(nrow(aug), nrow(sm$pdata))
	expect_true(all(is.finite(aug$.fitted)))

	# Zero-treatment-selection early exit on fetwfe(add_ridge = TRUE):
	# theta_hat and beta_hat must still satisfy D_inv %*% theta_hat[-1] == beta_hat.
	cc_ez <- genCoefs(
		G = 2,
		T = 4,
		d = 1,
		density = 0.5,
		eff_size = 0,
		seed = 6191
	)
	sm_ez <- simulateData(
		cc_ez,
		N = 30,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 6191
	)
	sm_ez$pdata[[sm_ez$response]] <- 8 *
		sm_ez$pdata[[sm_ez$covs[1L]]] +
		0.1 * sm_ez$pdata[[sm_ez$response]]
	fit_ez <- fetwfeWithSimulatedData(
		sm_ez,
		q = 1,
		lambda_selection = "bic",
		lambda.min = 0.1,
		nlambda = 10L,
		add_ridge = TRUE
	)
	expect_true(any(fit_ez$beta_hat != 0))
	expect_true(all(fit_ez$beta_hat[fit_ez$treat_inds] == 0))
	beta_from_theta_ez <- fetwfe:::untransformCoefImproved(
		beta_hat_mod = fit_ez$internal$theta_hat[-1L],
		first_inds = fetwfe:::getFirstInds(fit_ez$G, fit_ez$T),
		T = fit_ez$T,
		G = fit_ez$G,
		p = fit_ez$p,
		d = fit_ez$d,
		num_treats = length(fit_ez$treat_inds)
	)
	expect_equal(
		unname(beta_from_theta_ez),
		unname(fit_ez$beta_hat),
		tolerance = 1e-12
	)
})
