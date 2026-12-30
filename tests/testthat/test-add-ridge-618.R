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

	# Row-count precondition rejects mismatched nrow(M) != N * T.
	expect_error(fetwfe:::.gls_whiten_matrix(
		matrix(1, nrow = 3L, ncol = 2L),
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		N = 2L,
		T = 2L
	))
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

	# Matches grpreg:::newXG()'s `scale > 1e-6` filter on tiny-SD columns and
	# returns an all-zero grid when lmax == 0 (constant y).
	set.seed(61821)
	X_mix <- cbind(rnorm(30L), 5e-7 * rnorm(30L))
	y_mix <- X_mix[, 2L] * 1e7 + rnorm(30L, sd = 0.1)
	g_mix <- grpreg::gBridge(X_mix, y_mix, gamma = 0.5, nlambda = 10L)
	ours_mix <- fetwfe:::.bridge_lambda_grid(
		X_mix,
		y_mix,
		gamma = 0.5,
		nlambda = 10L
	)
	expect_equal(
		ours_mix[seq_len(length(g_mix$lambda))],
		g_mix$lambda,
		tolerance = 1e-12
	)
	expect_identical(
		fetwfe:::.bridge_lambda_grid(
			X1,
			rep(3, nrow(X1)),
			gamma = 0.5,
			nlambda = 5L
		),
		rep(0, 5L)
	)
	# All columns with sd <= 1e-6 hit `!any(keep)` and return rep(0, nlambda).
	expect_identical(
		fetwfe:::.bridge_lambda_grid(
			1e-7 * X1,
			y1,
			gamma = 0.5,
			nlambda = 5L
		),
		rep(0, 5L)
	)
	# Active 1e-4-SD column (above 1e-6, below 1e-2) is retained just like grpreg.
	set.seed(61822)
	X_mid <- cbind(rnorm(30L), 1e-4 * rnorm(30L))
	y_mid <- X_mid[, 2L] * 1e4 + rnorm(30L, sd = 0.05)
	g_mid <- grpreg::gBridge(X_mid, y_mid, gamma = 0.5, nlambda = 10L)
	ours_mid <- fetwfe:::.bridge_lambda_grid(
		X_mid,
		y_mid,
		gamma = 0.5,
		nlambda = 10L
	)
	expect_equal(
		ours_mid[seq_len(length(g_mid$lambda))],
		g_mid$lambda,
		tolerance = 1e-12
	)
})

test_that(".fit_augmented_path_centered() handles constant, tiny-varying, large-offset, degenerate, 1-col, and intercept restoration (#618)", {
	set.seed(6183)
	n <- 24L
	x1 <- rnorm(n)
	x2 <- rnorm(n)
	x_zero <- rep(0, n)
	# Include 1e-15 floating-point dust around 1/3 (below 1e-12 * col_rms) so
	# deleting EITHER `X_real_c[, is_const] <- 0` OR `X_ridge[, is_const] <- 0`
	# produces large spurious slopes on columns 3-4 at default lambda.min.
	x_const_nz <- rep(1 / 3, n) + 1e-15 * sign(x1)
	expect_gt(max(abs(x_const_nz - colMeans(cbind(x_const_nz)))), 0)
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
				0.0001,
				100L,
				FALSE
			)
		} else {
			fetwfe:::.bridge_lambda_grid(
				X_real,
				y_real,
				gamma = qval,
				nlambda = 100L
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

	# Large response-mean shift invariance (guards y_real centering before
	# appending zero ridge targets; skipping centering biases slopes by ~0.1).
	X_shift <- cbind(x1, x2)
	X_ridge_shift <- sqrt(0.5) * diag(2L)
	for (qval in c(0.5, 1)) {
		lam_sh <- if (qval == 1) {
			fetwfe:::.lasso_lambda_grid(
				fetwfe:::.lasso_lambda_max(X_shift, y_real) * (1 + 1e-12),
				0.001,
				20L,
				FALSE
			)
		} else {
			fetwfe:::.bridge_lambda_grid(
				X_shift,
				y_real,
				gamma = qval,
				nlambda = 20L
			)
		}
		f_base <- fetwfe:::.fit_augmented_path_centered(
			X_real = X_shift,
			y_real = y_real,
			X_ridge = X_ridge_shift,
			q = qval,
			lam_real = lam_sh
		)
		f_sh <- fetwfe:::.fit_augmented_path_centered(
			X_real = X_shift,
			y_real = y_real + 1000,
			X_ridge = X_ridge_shift,
			q = qval,
			lam_real = lam_sh
		)
		expect_equal(f_sh$beta[-1L, ], f_base$beta[-1L, ], tolerance = 1e-10)
		expect_equal(
			as.numeric(f_sh$beta[1L, ]),
			as.numeric(f_base$beta[1L, ]) + 1000,
			tolerance = 1e-10
		)
	}

	# Small-magnitude genuinely varying column (1e-14 * z) AND large-mean-offset
	# genuinely varying column (1e4 + z, sds / col_rms ~ 1e-4) must NOT be zeroed.
	z_tiny <- 1e-14 * rnorm(n)
	z_offset <- 1e4 + rnorm(n)
	X_tiny <- cbind(z_tiny, z_offset)
	y_tiny <- 2.0 *
		(z_tiny / sd(z_tiny)) +
		1.5 * (z_offset - mean(z_offset)) +
		rnorm(n, sd = 0.05)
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
	expect_gt(max(abs(fit_tiny$beta[3L, ])), 0)

	# Degenerate inputs (all columns constant-plus-dust, constant/dust y, or
	# q < 1 all-sub-1e-6 SDs) return an exact (p + 1) x L intercept-only null path.
	X_all_const <- cbind(1 + 1e-14 * x1, 2 + 1e-14 * x2)
	y_dust <- 1e12 + 1e-2 * x1
	for (qval in c(0.5, 1)) {
		f_ac <- fetwfe:::.fit_augmented_path_centered(
			X_real = X_all_const,
			y_real = y_real,
			X_ridge = sqrt(1e-5) * diag(2L),
			q = qval,
			lam_real = c(0.5, 0.1)
		)
		expect_identical(dim(f_ac$beta), c(3L, 2L))
		expect_identical(length(f_ac$lambda), 2L)
		expect_identical(max(abs(f_ac$beta[-1L, ])), 0)
		expect_equal(unname(f_ac$beta[1L, 1L]), mean(y_real), tolerance = 1e-12)

		f_cy <- fetwfe:::.fit_augmented_path_centered(
			X_real = X_shift,
			y_real = rep(7.5, n),
			X_ridge = sqrt(1e-5) * diag(2L),
			q = qval,
			lam_real = c(0.5, 0.1)
		)
		expect_identical(dim(f_cy$beta), c(3L, 2L))
		expect_identical(length(f_cy$lambda), 2L)
		expect_identical(max(abs(f_cy$beta[-1L, ])), 0)
		expect_equal(unname(f_cy$beta[1L, 1L]), 7.5, tolerance = 1e-12)

		# Constant-plus-1e-14-relative-dust y triggers relative y_sd <= 1e-13 * y_mag
		# even at data-scaled penalties where unguarded solvers fit nonzero slopes.
		lam_dust <- if (qval == 1) {
			fetwfe:::.lasso_lambda_grid(
				fetwfe:::.lasso_lambda_max(X_shift, y_dust) * (1 + 1e-12),
				0.001,
				10L,
				FALSE
			)
		} else {
			fetwfe:::.bridge_lambda_grid(
				X_shift,
				y_dust,
				gamma = qval,
				nlambda = 10L
			)
		}
		f_yd <- fetwfe:::.fit_augmented_path_centered(
			X_real = X_shift,
			y_real = y_dust,
			X_ridge = sqrt(1e-5) * diag(2L),
			q = qval,
			lam_real = lam_dust
		)
		expect_identical(dim(f_yd$beta), c(3L, 10L))
		expect_identical(length(f_yd$lambda), 10L)
		expect_identical(max(abs(f_yd$beta[-1L, ])), 0)
		expect_equal(unname(f_yd$beta[1L, 1L]), mean(y_dust), tolerance = 1e-2)
	}
	# Tiny genuinely varying y (1e-14 * x1) is NOT treated as constant.
	y_small <- 1e-14 * x1
	lam_small <- fetwfe:::.lasso_lambda_grid(
		fetwfe:::.lasso_lambda_max(X_shift, y_small) * (1 + 1e-12),
		0.001,
		10L,
		FALSE
	)
	f_ysm <- fetwfe:::.fit_augmented_path_centered(
		X_real = X_shift,
		y_real = y_small,
		X_ridge = sqrt(1e-5) * diag(2L),
		q = 1,
		lam_real = lam_small
	)
	expect_gt(max(abs(f_ysm$beta[2L, ])), 0)

	# Sub-1e-6 aug_sds null guard for q < 1, including centering and row-count
	# dilution boundary cases, plus non-degenerate 1e-4-SD q = 0.5 retention.
	f_sub_sd <- fetwfe:::.fit_augmented_path_centered(
		X_real = 1e-7 * X_shift,
		y_real = y_real,
		X_ridge = 1e-8 * diag(2L),
		q = 0.5,
		lam_real = c(0.5, 0.1)
	)
	expect_identical(dim(f_sub_sd$beta), c(3L, 2L))
	expect_identical(length(f_sub_sd$lambda), 2L)
	expect_identical(max(abs(f_sub_sd$beta[-1L, ])), 0)
	expect_equal(unname(f_sub_sd$beta[1L, 1L]), mean(y_real), tolerance = 1e-12)

	# Centering X_aug matters: 4 real rows ~ 0 + 20 ridge rows = 2e-6 has
	# uncentered RMS = 1.83e-6 (> 1e-6) but centered aug_sds = 7.45e-7 (<= 1e-6).
	f_sub_ctr <- fetwfe:::.fit_augmented_path_centered(
		X_real = 1e-7 * X_shift[seq_len(4L), , drop = FALSE],
		y_real = y_real[seq_len(4L)],
		X_ridge = matrix(2e-6, nrow = 20L, ncol = 2L),
		q = 0.5,
		lam_real = c(0.5, 0.1)
	)
	expect_identical(dim(f_sub_ctr$beta), c(3L, 2L))
	expect_identical(max(abs(f_sub_ctr$beta[-1L, ])), 0)

	# Row-count dilution matters: real sd = 1.2e-6 (> 1e-6) diluted by 24 zero
	# ridge rows drops aug_sds to 1.2e-6 / sqrt(2) = 8.49e-7 (<= 1e-6).
	X_dil <- sweep(X_shift, 2L, colMeans(X_shift), "-")
	X_dil <- sweep(X_dil, 2L, sqrt(colSums(X_dil^2) / n), "/") * 1.2e-6
	f_sub_dil <- fetwfe:::.fit_augmented_path_centered(
		X_real = X_dil,
		y_real = y_real,
		X_ridge = matrix(0, nrow = n, ncol = 2L),
		q = 0.5,
		lam_real = c(0.5, 0.1)
	)
	expect_identical(dim(f_sub_dil$beta), c(3L, 2L))
	expect_identical(max(abs(f_sub_dil$beta[-1L, ])), 0)

	# Non-degenerate 1e-4-SD q = 0.5 design fits nonzero slopes (not null-guarded).
	X_1e4 <- 1e-4 * X_shift
	lam_1e4 <- fetwfe:::.bridge_lambda_grid(
		X_1e4,
		y_real,
		gamma = 0.5,
		nlambda = 15L
	)
	f_1e4 <- fetwfe:::.fit_augmented_path_centered(
		X_real = X_1e4,
		y_real = y_real,
		X_ridge = 1e-5 * diag(2L),
		q = 0.5,
		lam_real = lam_1e4
	)
	expect_gt(max(abs(f_1e4$beta[-1L, ])), 0)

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

	# lambda_min_ratio forwarding via both .cv_augmented_label_free() and
	# .cv_grpreg_label_free() when gamma == 1.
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
	r_cap_wrap <- fetwfe:::.cv_grpreg_label_free(
		X = rbind(X_real, X_ridge),
		y = c(as.numeric(y_real), rep(0, p)),
		N = N,
		T = T_,
		gamma = 1,
		cv_folds = 3L,
		cv_seed = 42L,
		lambda_min_ratio = 0.05
	)
	expect_equal(
		min(r_cap_wrap$lambda) / max(r_cap_wrap$lambda),
		0.05,
		tolerance = 1e-10
	)

	# High-dim p >= NT uses the 0.01 default ratio for gamma = 1 CV.
	X_hd <- matrix(rnorm(6L * 2L * 14L), nrow = 12L, ncol = 14L)
	y_hd <- X_hd[, 1L] + rnorm(12L, sd = 0.2)
	r_hd <- fetwfe:::.cv_augmented_label_free(
		X_real = X_hd,
		y_real = y_hd,
		X_ridge = sqrt(1e-5) * diag(14L),
		N = 6L,
		T = 2L,
		gamma = 1,
		cv_folds = 3L,
		cv_seed = 42L
	)
	expect_equal(
		min(r_hd$lambda) / max(r_hd$lambda),
		0.01,
		tolerance = 1e-10
	)

	# Constant response returns null path cleanly for both gamma = 1 and 0.5.
	for (qval in c(0.5, 1)) {
		r_null <- fetwfe:::.cv_augmented_label_free(
			X_real = X_real,
			y_real = rep(5, N * T_),
			X_ridge = X_ridge,
			N = N,
			T = T_,
			gamma = qval,
			cv_folds = 3L,
			cv_seed = 42L
		)
		expect_identical(max(abs(r_null$fit$beta[-1L, ])), 0)
		expect_equal(unname(r_null$fit$beta[1L, 1L]), 5, tolerance = 1e-12)
	}

	# One constant training fold while full y_real is non-constant (2-fold CV):
	# a single non-10 entry guarantees exactly one training fold is identically 10.
	y_one_const <- rep(10, N * T_)
	y_one_const[1L] <- 14
	orig_fit_oc <- fetwfe:::.fit_augmented_path_centered
	for (qval in c(0.5, 1)) {
		fold_y_sds <- numeric(0)
		fold_outs <- list()
		oc_idx <- 0L
		r_oc <- testthat::with_mocked_bindings(
			.fit_augmented_path_centered = function(
				X_real,
				y_real,
				X_ridge,
				q,
				lam_real,
				warn = TRUE
			) {
				oc_idx <<- oc_idx + 1L
				out <- orig_fit_oc(
					X_real = X_real,
					y_real = y_real,
					X_ridge = X_ridge,
					q = q,
					lam_real = lam_real,
					warn = warn
				)
				if (oc_idx > 1L) {
					fold_y_sds <<- c(fold_y_sds, stats::sd(y_real))
					fold_outs[[length(fold_outs) + 1L]] <<- out
				}
				out
			},
			.package = "fetwfe",
			fetwfe:::.cv_augmented_label_free(
				X_real = X_real,
				y_real = y_one_const,
				X_ridge = X_ridge,
				N = N,
				T = T_,
				gamma = qval,
				cv_folds = 2L,
				cv_seed = 42L
			)
		)
		# Verify exactly one training fold was truly constant and returned exact
		# intercept 10 with zero slopes across the entire grid.
		const_k <- which(fold_y_sds == 0)
		expect_identical(length(const_k), 1L)
		fk_const <- fold_outs[[const_k]]
		expect_identical(max(abs(fk_const$beta[-1L, ])), 0)
		expect_equal(
			as.numeric(fk_const$beta[1L, ]),
			rep(10, ncol(fk_const$beta)),
			tolerance = 1e-12
		)
		# Verify lambda.min equals manual OOF MSE argmin over the same 2 folds.
		ord_oc <- fetwfe:::.cv_unit_order(X_real, N, T_, y_one_const)
		fold_oc <- fetwfe:::.with_preserved_rng(42L, {
			fetwfe:::.cv_row_folds(
				n = nrow(X_real),
				N = N,
				T = T_,
				K = 2L,
				ord = ord_oc
			)
		})
		min_l <- length(r_oc$lambda)
		sq_ref <- matrix(NA_real_, nrow = nrow(X_real), ncol = min_l)
		for (k in seq_len(2L)) {
			te <- fold_oc == k
			fk <- fold_outs[[k]]
			preds <- sweep(
				as.matrix(
					X_real[te, , drop = FALSE] %*%
						fk$beta[-1L, seq_len(min_l), drop = FALSE]
				),
				2L,
				as.numeric(fk$beta[1L, seq_len(min_l)]),
				"+"
			)
			sq_ref[te, ] <- (y_one_const[te] - preds)^2
		}
		expect_equal(
			r_oc$lambda.min,
			r_oc$lambda[which.min(colMeans(sq_ref))],
			tolerance = 1e-12
		)
	}

	# Path truncation alignment, fold warn = FALSE forwarding, and single
	# post-alignment truncation warning in .cv_augmented_label_free().
	orig_fit_aug <- fetwfe:::.fit_augmented_path_centered
	warn_log <- logical(0)
	call_idx <- 0L
	cv_trunc <- NULL
	expect_warning(
		cv_trunc <- testthat::with_mocked_bindings(
			.fit_augmented_path_centered = function(
				X_real,
				y_real,
				X_ridge,
				q,
				lam_real,
				warn = TRUE
			) {
				call_idx <<- call_idx + 1L
				warn_log <<- c(warn_log, warn)
				res <- orig_fit_aug(
					X_real = X_real,
					y_real = y_real,
					X_ridge = X_ridge,
					q = q,
					lam_real = lam_real,
					warn = warn
				)
				if (call_idx == 2L) {
					res$lambda <- res$lambda[seq_len(40L)]
					res$beta <- res$beta[, seq_len(40L), drop = FALSE]
				}
				res
			},
			.package = "fetwfe",
			fetwfe:::.cv_augmented_label_free(
				X_real = X_real,
				y_real = as.numeric(y_real),
				X_ridge = X_ridge,
				N = N,
				T = T_,
				gamma = 0.5,
				cv_folds = 3L,
				cv_seed = 42L
			)
		),
		"truncated the CV penalty path to 40 of 100"
	)
	expect_identical(warn_log, c(TRUE, FALSE, FALSE, FALSE))
	expect_identical(length(cv_trunc$lambda), 40L)
	expect_identical(ncol(cv_trunc$fit$beta), 40L)
	expect_identical(length(cv_trunc$fit$lambda), 40L)

	# Nontrivial X_ridge genuinely enters all four penalized paths:
	# BIC q = 1 (.fit_lasso_glmnet_path), BIC q = 0.5 (.fit_bridge_with_lambda_path),
	# CV full fit, and CV fold fits (shifting lambda.min when folds keep X_ridge).
	set.seed(6199)
	N_r <- 10L
	T_r <- 2L
	p_r <- 6L
	X_r <- matrix(rnorm(N_r * T_r * p_r), nrow = N_r * T_r, ncol = p_r)
	X_r[, 2L] <- X_r[, 1L] + rnorm(N_r * T_r, sd = 0.02)
	y_r <- 1.5 *
		X_r[, 1L] -
		1.5 * X_r[, 2L] +
		0.8 * X_r[, 3L] +
		rnorm(N_r * T_r, sd = 0.8)
	X_ridge_big <- sqrt(2.0) * diag(p_r)
	X_ridge_zero <- matrix(0, nrow = p_r, ncol = p_r)
	n_r <- nrow(X_r)

	bic_q1_big <- fetwfe:::.fit_lasso_glmnet_path(
		X_final_scaled = rbind(X_r, X_ridge_big),
		y_final = c(y_r, rep(0, p_r)),
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 25L,
		n_real = n_r
	)
	bic_q1_z <- fetwfe:::.fit_lasso_glmnet_path(
		X_final_scaled = rbind(X_r, X_ridge_zero),
		y_final = c(y_r, rep(0, p_r)),
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 25L,
		n_real = n_r
	)
	expect_gt(
		max(abs(bic_q1_big$fit$beta[-1L, ] - bic_q1_z$fit$beta[-1L, ])),
		0.1
	)

	bic_q5_big <- fetwfe:::.fit_bridge_with_lambda_path(
		X_final_scaled = rbind(X_r, X_ridge_big),
		y_final = c(y_r, rep(0, p_r)),
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 25L,
		verbose = FALSE,
		n_real = n_r
	)
	bic_q5_z <- fetwfe:::.fit_bridge_with_lambda_path(
		X_final_scaled = rbind(X_r, X_ridge_zero),
		y_final = c(y_r, rep(0, p_r)),
		q = 0.5,
		lambda.max = NA,
		lambda.min = NA,
		nlambda = 25L,
		verbose = FALSE,
		n_real = n_r
	)
	expect_gt(
		max(abs(bic_q5_big$fit$beta[-1L, ] - bic_q5_z$fit$beta[-1L, ])),
		0.1
	)

	cv_big <- fetwfe:::.cv_augmented_label_free(
		X_real = X_r,
		y_real = y_r,
		X_ridge = X_ridge_big,
		N = N_r,
		T = T_r,
		gamma = 1,
		cv_folds = 5L,
		cv_seed = 7L
	)
	cv_zero <- fetwfe:::.cv_augmented_label_free(
		X_real = X_r,
		y_real = y_r,
		X_ridge = X_ridge_zero,
		N = N_r,
		T = T_r,
		gamma = 1,
		cv_folds = 5L,
		cv_seed = 7L
	)
	expect_gt(max(abs(cv_big$fit$beta[-1L, ] - cv_zero$fit$beta[-1L, ])), 0.1)
	expect_gt(abs(cv_big$lambda.min - cv_zero$lambda.min), 1e-3)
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
		f_user <- suppressWarnings(fetwfeWithSimulatedData(
			sm,
			q = qval,
			lambda_selection = "bic",
			lambda.max = 0.8,
			lambda.min = 0.05,
			nlambda = 20L,
			add_ridge = TRUE
		))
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
	skip_on_cran()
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
	expect_identical(f1$lambda_star_model_size, f0$lambda_star_model_size)
	expect_equal(f1$att_hat, f0$att_hat, tolerance = 1e-6)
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
	fit_base <- fetwfeWithSimulatedData(sm_col, q = 1, add_ridge = TRUE)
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
	expect_equal(fit_col$att_hat, fit_base$att_hat, tolerance = 1e-5)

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

	# Rescaling a custom fusion_matrix leaves add_ridge = TRUE fits unchanged
	# because the standardized-beta ridge basis cancels the D scaling (#671).
	cc_fm <- genCoefs(
		G = 3,
		T = 5,
		d = 1,
		density = 0.5,
		eff_size = 1.5,
		seed = 41
	)
	sm_fm <- simulateData(
		cc_fm,
		N = 60,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 41
	)
	D_fm <- diag(fetwfe:::getNumTreats(3L, 5L))
	D_fm[cbind(2:nrow(D_fm), seq_len(nrow(D_fm) - 1L))] <- -0.5
	fit_fm_att <- function(k) {
		fetwfeWithSimulatedData(
			sm_fm,
			lambda_selection = "bic",
			add_ridge = TRUE,
			fusion_matrix = k * D_fm
		)$att_hat
	}
	expect_equal(fit_fm_att(1e-3), fit_fm_att(1), tolerance = 1e-6)

	# 1-unit-cohort panel with covariates: zero-variance X_beta_gls columns must
	# receive scale_beta = 0 (not my_scale()'s 1 fallback), preserving
	# covariate-unit invariance under extreme rescaling (1e-6).
	set.seed(61881)
	N_1c <- 30L
	T_1c <- 5L
	x1_u <- rnorm(N_1c)
	# Exact binary value so the 1-unit cohort's demeaned X_ints interactions
	# are identically 0 (zero-SD columns in X_beta_gls).
	x1_u[9L] <- 0.5
	pd_1c <- data.frame(
		unit = rep(paste0("u", seq_len(N_1c)), each = T_1c),
		time = rep(seq_len(T_1c), times = N_1c),
		treat = 0L,
		x1 = rep(x1_u, each = T_1c)
	)
	pd_1c$treat[pd_1c$unit %in% paste0("u", 1:8) & pd_1c$time >= 2L] <- 1L
	pd_1c$treat[pd_1c$unit == "u9" & pd_1c$time >= 3L] <- 1L
	pd_1c$treat[pd_1c$unit %in% paste0("u", 10:18) & pd_1c$time >= 4L] <- 1L
	pd_1c$y <- 3.0 *
		pd_1c$treat +
		2.5 * pd_1c$treat * pd_1c$x1 +
		0.7 * pd_1c$x1 +
		rnorm(nrow(pd_1c), sd = 0.4)
	pd_1c_sc <- pd_1c
	pd_1c_sc$x1 <- pd_1c_sc$x1 * 1e-6

	for (qval in c(0.5, 1)) {
		for (sel in c("bic", "cv")) {
			f_raw <- fetwfe(
				pdata = pd_1c,
				time_var = "time",
				unit_var = "unit",
				treatment = "treat",
				response = "y",
				covs = "x1",
				sig_eps_sq = 0.16,
				sig_eps_c_sq = 0.05,
				q = qval,
				lambda_selection = sel,
				cv_folds = 3L,
				add_ridge = TRUE
			)
			f_sc <- fetwfe(
				pdata = pd_1c_sc,
				time_var = "time",
				unit_var = "unit",
				treatment = "treat",
				response = "y",
				covs = "x1",
				sig_eps_sq = 0.16,
				sig_eps_c_sq = 0.05,
				q = qval,
				lambda_selection = sel,
				cv_folds = 3L,
				add_ridge = TRUE
			)
			expect_equal(f_sc$att_hat, f_raw$att_hat, tolerance = 1e-6)
			expect_equal(f_sc$catt_hats, f_raw$catt_hats, tolerance = 1e-6)
			expect_identical(
				f_sc$lambda_star_model_size,
				f_raw$lambda_star_model_size
			)
			expect_equal(
				unname(f_sc$beta_hat[f_sc$treat_int_inds] * 1e-6),
				unname(f_raw$beta_hat[f_raw$treat_int_inds]),
				tolerance = 1e-6
			)
		}
	}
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

	# Exact 1 + lambda_ridge / (NT - 1) un-shrink on etwfe(), twfeCovs(), and
	# betwfe() main path (small-NT panel so lr / (NT - 1) >> 1e-12).
	cc_ex <- genCoefs(
		G = 2,
		T = 4,
		d = 1,
		density = 0.8,
		eff_size = 2,
		seed = 61891
	)
	sm_ex <- simulateData(
		cc_ex,
		N = 25,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 61891
	)
	for (fn in list(etwfeWithSimulatedData, twfeCovsWithSimulatedData)) {
		orig_prep <- fetwfe:::prep_for_etwfe_regression
		cap_prep <- NULL
		e_ex <- testthat::with_mocked_bindings(
			prep_for_etwfe_regression = function(...) {
				out <- orig_prep(...)
				cap_prep <<- out
				out
			},
			.package = "fetwfe",
			fn(sm_ex, add_ridge = TRUE)
		)
		lm_raw <- stats::lm.fit(cap_prep$X_final_scaled, cap_prep$y_final)
		raw_slopes <- as.numeric(lm_raw$coefficients)
		raw_slopes[is.na(raw_slopes)] <- 0
		raw_unscaled <- raw_slopes / cap_prep$scale_scale
		unshrink_ex <- 1 + cap_prep$lambda_ridge / (e_ex$N * e_ex$T - 1)
		expect_equal(
			unname(e_ex$beta_hat),
			unname(raw_unscaled * unshrink_ex),
			tolerance = 1e-12
		)
		expect_gt(max(abs(e_ex$beta_hat - raw_unscaled)), 1e-7)
	}

	# betwfe() main path (non-zero treatment effects) applies exact un-shrink.
	orig_bic_main <- fetwfe:::getBetaBIC
	cap_be_main <- NULL
	fit_be_main <- testthat::with_mocked_bindings(
		getBetaBIC = function(...) {
			out <- orig_bic_main(...)
			cap_be_main <<- out
			out
		},
		.package = "fetwfe",
		betwfeWithSimulatedData(
			sm_ex,
			q = 0.5,
			lambda_selection = "bic",
			add_ridge = TRUE
		)
	)
	expect_true(any(fit_be_main$beta_hat[fit_be_main$treat_inds] != 0))
	lr_be_m <- 1e-5 * sqrt(fit_be_main$p / (fit_be_main$N * fit_be_main$T))
	unshrink_be_m <- 1 + lr_be_m / (fit_be_main$N * fit_be_main$T - 1)
	raw_slopes_m <- cap_be_main$theta_hat[-1L] * sqrt(fit_be_main$sig_eps_sq)
	expect_equal(
		unname(fit_be_main$beta_hat),
		unname(raw_slopes_m * unshrink_be_m),
		tolerance = 1e-12
	)
	expect_gt(max(abs(fit_be_main$beta_hat - raw_slopes_m)), 1e-7)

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
		suppressWarnings(betwfeWithSimulatedData(
			sm_sm,
			q = 1,
			lambda_selection = "bic",
			lambda.min = 0.1,
			nlambda = 10L,
			add_ridge = TRUE
		))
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
	orig_bic_fe <- fetwfe:::getBetaBIC
	orig_prep_fe <- fetwfe:::prep_for_etwfe_regression
	cap_bic_fe <- NULL
	cap_prep_fe <- NULL
	fit <- testthat::with_mocked_bindings(
		getBetaBIC = function(...) {
			out <- orig_bic_fe(...)
			cap_bic_fe <<- out
			out
		},
		prep_for_etwfe_regression = function(...) {
			out <- orig_prep_fe(...)
			cap_prep_fe <<- out
			out
		},
		.package = "fetwfe",
		fetwfeWithSimulatedData(
			sm,
			q = 0.5,
			lambda_selection = "bic",
			add_ridge = TRUE
		)
	)
	expect_gt(fit$lambda_star_model_size, 0L)
	expect_true(any(fit$beta_hat[fit$treat_inds] != 0))

	# Verify un-shrunk intercept theta_hat[1L] adjusts by
	# -(unshrink - 1) * sum(scale_center * raw_slopes).
	unshrink_fe <- 1 + cap_prep_fe$lambda_ridge / (fit$N * fit$T - 1)
	raw_theta_fe <- cap_bic_fe$theta_hat * sqrt(fit$sig_eps_sq)
	expected_a0_fe <- raw_theta_fe[1L] -
		(unshrink_fe - 1) * sum(cap_prep_fe$scale_center * raw_theta_fe[-1L])
	expect_equal(
		unname(fit$internal$theta_hat[1L]),
		unname(expected_a0_fe),
		tolerance = 1e-12
	)
	expect_gt(abs(fit$internal$theta_hat[1L] - raw_theta_fe[1L]), 1e-8)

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
	ord_pd <- order(sm$pdata[[sm$unit_var]], sm$pdata[[sm$time_var]])
	X_ints_fit <- fit$internal$X_ints
	expected_fitted <- as.vector(X_ints_fit %*% fit$beta_hat) -
		sum(colMeans(X_ints_fit) * fit$beta_hat) +
		mean(sm$pdata[[sm$response]])
	expect_equal(aug$.fitted[ord_pd], expected_fitted, tolerance = 1e-12)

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
	fit_ez <- suppressWarnings(fetwfeWithSimulatedData(
		sm_ez,
		q = 1,
		lambda_selection = "bic",
		lambda.min = 0.1,
		nlambda = 10L,
		add_ridge = TRUE
	))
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
