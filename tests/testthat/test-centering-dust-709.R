# Cohort-constant and globally constant covariate centering dust guards (#709).

test_that("genTreatInts zeroes cohort-constant and near-constant covariate interactions (#709)", {
	N <- 6L
	T_ <- 3L
	G <- 2L
	N_UNTREATED <- 2L
	unit_id <- rep(seq_len(N), each = T_)
	time_id <- rep(seq_len(T_), times = N)

	cohort_fe <- matrix(0, nrow = N * T_, ncol = G)
	cohort_fe[unit_id %in% c(3L, 4L), 1L] <- 1
	cohort_fe[unit_id %in% c(5L, 6L), 2L] <- 1

	# Treatment dummies: cohort 1 treated in t >= 2; cohort 2 treated in t == 3.
	treat_mat_long <- cbind(
		as.numeric(cohort_fe[, 1L] == 1 & time_id == 2L),
		as.numeric(cohort_fe[, 1L] == 1 & time_id == 3L),
		as.numeric(cohort_fe[, 2L] == 1 & time_id == 3L)
	)
	n_treats <- ncol(treat_mat_long)

	# d = 4: exact 0.7 in cohort 1, portable 0.1+0.2 vs 0.3 in cohort 1,
	# explicit 1e-15 perturbation in cohort 1, and genuinely varying covariate.
	x_exact07 <- c(0.1, 0.9, 0.7, 0.7, 0.2, 0.8)
	x_near03 <- c(0.1, 0.9, 0.1 + 0.2, 0.3, 0.2, 0.8)
	x_pert15 <- c(1.0, 2.0, 10.0, 10.0 + 1e-15, 3.0, 4.0)
	x_vary <- c(1.0, 3.0, 2.0, 5.0, 4.0, 9.0)
	X_long <- cbind(
		rep(x_exact07, each = T_),
		rep(x_near03, each = T_),
		rep(x_pert15, each = T_),
		rep(x_vary, each = T_)
	)

	res <- fetwfe:::genTreatInts(
		treat_mat_long = treat_mat_long,
		X_long = X_long,
		n_treats = n_treats,
		cohort_fe = cohort_fe,
		N = N,
		T = T_,
		G = G,
		d = ncol(X_long),
		N_UNTREATED = N_UNTREATED
	)

	# Cohort 1 uses treatment columns 1 and 2; its covariates 1..3 must be exact 0.
	c1_const_cols <- c(1L, 2L, 3L, 5L, 6L, 7L)
	expect_identical(max(abs(res[, c1_const_cols])), 0)

	# Varying covariate (col 4) matches unguarded cohort centering.
	c1_inds <- which(cohort_fe[, 1L] == 1)
	ref_c1_vary <- as.numeric(scale(
		X_long[c1_inds, 4L, drop = FALSE],
		center = TRUE,
		scale = FALSE
	))
	expect_equal(
		res[c1_inds, 4L],
		treat_mat_long[c1_inds, 1L] * ref_c1_vary,
		tolerance = 1e-12
	)
	expect_equal(
		res[c1_inds, 8L],
		treat_mat_long[c1_inds, 2L] * ref_c1_vary,
		tolerance = 1e-12
	)

	# Single-covariate (d = 1L) shape preservation and all-zero column handling.
	res_d1 <- fetwfe:::genTreatInts(
		treat_mat_long = treat_mat_long,
		X_long = X_long[, 2L, drop = FALSE],
		n_treats = n_treats,
		cohort_fe = cohort_fe,
		N = N,
		T = T_,
		G = G,
		d = 1L,
		N_UNTREATED = N_UNTREATED
	)
	expect_true(is.matrix(res_d1))
	expect_identical(dim(res_d1), c(N * T_, n_treats))
	expect_identical(max(abs(res_d1[, 1L:2L])), 0)

	res_zero <- fetwfe:::genTreatInts(
		treat_mat_long = treat_mat_long,
		X_long = matrix(0, nrow = N * T_, ncol = 2L),
		n_treats = n_treats,
		cohort_fe = cohort_fe,
		N = N,
		T = T_,
		G = G,
		d = 2L,
		N_UNTREATED = N_UNTREATED
	)
	expect_false(anyNA(res_zero))
	expect_identical(max(abs(res_zero)), 0)

	# N_UNTREATED = 0L emits no 0-row max() warnings and leaves no NAs.
	N_nnt <- 4L
	u_nnt <- rep(seq_len(N_nnt), each = T_)
	t_nnt <- rep(seq_len(T_), times = N_nnt)
	cfe_nnt <- cbind(
		as.numeric(u_nnt %in% c(1L, 2L)),
		as.numeric(u_nnt %in% c(3L, 4L))
	)
	tm_nnt <- cbind(
		as.numeric(cfe_nnt[, 1L] == 1 & t_nnt >= 2L),
		as.numeric(cfe_nnt[, 2L] == 1 & t_nnt == 3L)
	)
	X_nnt <- cbind(
		rep(c(0.1 + 0.2, 0.3, 1.0, 2.0), each = T_),
		rep(c(0.7, 0.7, 3.0, 4.0), each = T_)
	)
	expect_no_warning(
		res_nnt <- fetwfe:::genTreatInts(
			treat_mat_long = tm_nnt,
			X_long = X_nnt,
			n_treats = ncol(tm_nnt),
			cohort_fe = cfe_nnt,
			N = N_nnt,
			T = T_,
			G = 2L,
			d = 2L,
			N_UNTREATED = 0L
		)
	)
	expect_false(anyNA(res_nnt))
	expect_identical(max(abs(res_nnt[, 1L:2L])), 0)

	# Never-treated centering zeroing tested directly with synthetic 1s on
	# unt_row_inds so 0 * dust cannot mask unzeroed never-treated rows.
	unt_inds <- which(rowSums(cohort_fe) == 0)
	X_unt_const <- cbind(
		rep(c(0.7, 0.7, 1.0, 2.0, 3.0, 4.0), each = T_),
		rep(c(0.1 + 0.2, 0.3, 1.0, 2.0, 3.0, 4.0), each = T_)
	)
	tm_probe_unt <- matrix(0, nrow = N * T_, ncol = 1L)
	tm_probe_unt[unt_inds, 1L] <- 1
	res_unt <- fetwfe:::genTreatInts(
		treat_mat_long = tm_probe_unt,
		X_long = X_unt_const,
		n_treats = 1L,
		cohort_fe = cohort_fe,
		N = N,
		T = T_,
		G = G,
		d = 2L,
		N_UNTREATED = N_UNTREATED
	)
	expect_identical(max(abs(res_unt[unt_inds, , drop = FALSE])), 0)
})

test_that("genTreatInts preserves large-offset and tiny-magnitude varying covariates (#709)", {
	N <- 6L
	T_ <- 3L
	G <- 1L
	N_UNTREATED <- 2L
	unit_id <- rep(seq_len(N), each = T_)
	time_id <- rep(seq_len(T_), times = N)

	cohort_fe <- matrix(as.numeric(unit_id >= 3L), nrow = N * T_, ncol = 1L)
	treat_mat_long <- matrix(
		as.numeric(cohort_fe[, 1L] == 1 & time_id == 3L),
		nrow = N * T_,
		ncol = 1L
	)

	unit_offset <- c(-2, 2, -1, 0, 1, 2)
	X_long <- cbind(
		rep(1e10 + unit_offset, each = T_),
		rep(1e-14 * unit_offset, each = T_)
	)

	res <- fetwfe:::genTreatInts(
		treat_mat_long = treat_mat_long,
		X_long = X_long,
		n_treats = 1L,
		cohort_fe = cohort_fe,
		N = N,
		T = T_,
		G = G,
		d = 2L,
		N_UNTREATED = N_UNTREATED
	)

	c1_inds <- which(cohort_fe[, 1L] == 1)
	ref_large <- treat_mat_long[c1_inds, 1L] *
		as.numeric(scale(
			X_long[c1_inds, 1L, drop = FALSE],
			center = TRUE,
			scale = FALSE
		))
	ref_tiny <- treat_mat_long[c1_inds, 1L] *
		as.numeric(scale(
			X_long[c1_inds, 2L, drop = FALSE],
			center = TRUE,
			scale = FALSE
		))

	expect_gt(max(abs(res[c1_inds, 1L])), 0)
	expect_equal(res[c1_inds, 1L], ref_large, tolerance = 1e-10)

	# Scale-normalize before expect_equal() to avoid testthat 3e's
	# relative/absolute tolerance switch near 1e-14.
	expect_gt(max(abs(res[c1_inds, 2L])), 0)
	expect_equal(
		res[c1_inds, 2L] / 1e-14,
		ref_tiny / 1e-14,
		tolerance = 1e-10
	)

	# Varying cohort containing a unit equal to the cohort mean (c(-1, 0, 1)):
	# raw range is 2 while the cohort mean is 0, so the column stays active.
	N_m <- 5L
	u_m <- rep(seq_len(N_m), each = T_)
	t_m <- rep(seq_len(T_), times = N_m)
	cfe_m <- matrix(as.numeric(u_m >= 3L), nrow = N_m * T_, ncol = 1L)
	tm_m <- matrix(
		as.numeric(cfe_m[, 1L] == 1 & t_m == 3L),
		nrow = N_m * T_,
		ncol = 1L
	)
	X_m <- matrix(rep(c(0, 0, -1, 0, 1), each = T_), ncol = 1L)
	res_m <- fetwfe:::genTreatInts(
		treat_mat_long = tm_m,
		X_long = X_m,
		n_treats = 1L,
		cohort_fe = cfe_m,
		N = N_m,
		T = T_,
		G = 1L,
		d = 1L,
		N_UNTREATED = 2L
	)
	c1_m <- which(cfe_m[, 1L] == 1)
	ref_m <- tm_m[c1_m, 1L] *
		as.numeric(scale(
			X_m[c1_m, 1L, drop = FALSE],
			center = TRUE,
			scale = FALSE
		))
	expect_gt(max(abs(res_m[c1_m, 1L])), 0)
	expect_equal(res_m[c1_m, 1L], ref_m, tolerance = 1e-12)

	# Tight-boundary varying cohort (1 + 2e-12 * alt across 20 treated units):
	# raw range / max(|raw|) ~= 4e-12 > 1e-12 stays active.
	N_tb <- 22L
	u_tb <- rep(seq_len(N_tb), each = T_)
	t_tb <- rep(seq_len(T_), times = N_tb)
	cfe_tb <- matrix(as.numeric(u_tb >= 3L), nrow = N_tb * T_, ncol = 1L)
	tm_tb <- matrix(
		as.numeric(cfe_tb[, 1L] == 1 & t_tb == 3L),
		nrow = N_tb * T_,
		ncol = 1L
	)
	x_tb_u <- c(0, 0, 1 + 2e-12 * rep(c(1, -1), 10L))
	X_tb <- matrix(rep(x_tb_u, each = T_), ncol = 1L)
	res_tb <- fetwfe:::genTreatInts(
		treat_mat_long = tm_tb,
		X_long = X_tb,
		n_treats = 1L,
		cohort_fe = cfe_tb,
		N = N_tb,
		T = T_,
		G = 1L,
		d = 1L,
		N_UNTREATED = 2L
	)
	expect_gt(max(abs(res_tb[which(cfe_tb[, 1L] == 1), 1L])), 0)
})

test_that("genTreatInts zeroes a constant covariate in a large cohort (#709)", {
	# colMeans() summation error grows with cohort row count; raw-range
	# detection in .const_cols() remains exact at any cohort size.
	N <- 20002L
	T_ <- 5L
	unit_id <- rep(seq_len(N), each = T_)
	time_id <- rep(seq_len(T_), times = N)
	treated <- unit_id > 2L
	res <- fetwfe:::genTreatInts(
		treat_mat_long = matrix(as.numeric(treated & time_id == T_), ncol = 1L),
		X_long = matrix(0.7, nrow = N * T_, ncol = 1L),
		n_treats = 1L,
		cohort_fe = matrix(as.numeric(treated), ncol = 1L),
		N = N,
		T = T_,
		G = 1L,
		d = 1L,
		N_UNTREATED = 2L
	)
	expect_identical(max(abs(res)), 0)
})

test_that(".const_cols and my_scale zero constant dust at any size while keeping boundary columns (#709)", {
	n <- 20L
	n_rms <- 100L
	alt_rms <- rep(c(1, -1), length.out = n_rms)

	# Direct unit test of .const_cols(): 0-row, 0-col, 1-row, constant/near-constant
	# (positive, all-negative, zero, large-N, overflow-scale), varying, and non-finite.
	expect_no_warning(
		cc_0row <- fetwfe:::.const_cols(matrix(
			numeric(0),
			nrow = 0L,
			ncol = 2L
		))
	)
	expect_identical(cc_0row, c(TRUE, TRUE))
	expect_identical(
		fetwfe:::.const_cols(matrix(numeric(0), nrow = 5L, ncol = 0L)),
		logical(0)
	)
	expect_identical(
		fetwfe:::.const_cols(matrix(c(1, 2), nrow = 1L)),
		c(TRUE, TRUE)
	)
	expect_identical(
		fetwfe:::.const_cols(matrix(0.7, nrow = 100000L, ncol = 1L)),
		TRUE
	)
	# Wide-range integer columns must not overflow 32-bit integer subtraction.
	expect_no_warning(
		cc_int_ovf <- fetwfe:::.const_cols(
			matrix(c(-1500000000L, 1500000000L), ncol = 1L)
		)
	)
	expect_identical(cc_int_ovf, FALSE)

	set.seed(7091L)
	z <- rnorm(n)
	x_cc_in <- cbind(
		c_pos = c(0.1 + 0.2, rep(0.3, n - 1L)),
		c_neg = c(-0.1 - 0.2, rep(-0.3, n - 1L)),
		c_near13 = 1 + 1e-13 * rep(c(1, -1), length.out = n),
		c_zero = rep(0, n),
		c_ovf_neg = rep(-1e200, n),
		v_unit = c(0, 1, rep(0, n - 2L)),
		v_span = c(-1e308, 1e308, rep(0, n - 2L)),
		v_tight = 1 + 2e-12 * rep(c(1, -1), length.out = n),
		v_tiny = 1e-14 * rep(c(1, -1), length.out = n),
		v_ovf = 1e155 + 1e153 * z,
		v_inf_pos = c(0, Inf, rep(0, n - 2L)),
		v_inf_neg = c(-Inf, 0, rep(0, n - 2L)),
		v_inf_both = rep(Inf, n),
		v_na = c(1, NA, rep(1, n - 2L))
	)
	expect_identical(
		unname(fetwfe:::.const_cols(x_cc_in)),
		c(rep(TRUE, 5L), rep(FALSE, 9L))
	)

	# Single-column exact 0.7 with colnames.
	x_07 <- matrix(rep(0.7, n), ncol = 1L, dimnames = list(NULL, "c07"))
	ms_07 <- fetwfe:::my_scale(x_07)
	expect_true(is.matrix(ms_07))
	expect_identical(dim(ms_07), c(n, 1L))
	expect_identical(colnames(ms_07), "c07")
	expect_identical(max(abs(ms_07)), 0)
	expect_identical(unname(attr(ms_07, "scaled:scale")), 1)

	# Large-N constant 0.7 (100,000 rows) is still exact 0 with scale 1.
	ms_100k <- fetwfe:::my_scale(matrix(0.7, nrow = 100000L, ncol = 1L))
	expect_identical(max(abs(ms_100k)), 0)
	expect_identical(unname(attr(ms_100k, "scaled:scale")), 1)

	# Single-column portable near-constant without colnames.
	x_nc <- matrix(c(0.1 + 0.2, rep(0.3, n - 1L)), ncol = 1L)
	ms_nc <- fetwfe:::my_scale(x_nc)
	expect_identical(max(abs(ms_nc)), 0)
	expect_identical(unname(attr(ms_nc, "scaled:scale")), 1)

	# Underflow column where sds == 0 while .const_cols() is FALSE never divides by 0.
	ms_uf <- fetwfe:::my_scale(
		matrix(1e-200 * rep(c(-1, 1), length.out = n), ncol = 1L)
	)
	expect_identical(max(abs(ms_uf)), 0)
	expect_identical(unname(attr(ms_uf, "scaled:scale")), 1)

	# Multi-column matrix mixing constant/near-constant/zero and boundary varying columns.
	X_mix <- cbind(
		c07 = rep(0.7, n),
		c_nc = c(0.1 + 0.2, rep(0.3, n - 1L)),
		c_zero = rep(0, n),
		v_tiny = 1e-14 * z,
		v_large = 1e10 + z,
		v_ovf = 1e155 + 1e153 * z,
		v_unit = z
	)
	ms_mix <- fetwfe:::my_scale(X_mix)
	expect_identical(colnames(ms_mix), colnames(X_mix))
	expect_identical(max(abs(ms_mix[, 1L:3L])), 0)
	expect_identical(unname(attr(ms_mix, "scaled:scale")[1L:3L]), rep(1, 3L))
	expect_equal(
		unname(apply(ms_mix[, 4L:7L], 2L, sd)),
		rep(1, 4L),
		tolerance = 1e-12
	)
	expect_true(all(is.finite(attr(ms_mix, "scaled:scale")[4L:7L])))
	expect_true(all(attr(ms_mix, "scaled:scale")[4L:7L] > 0))

	# Tight-boundary varying column at n = 100 stays active.
	ms_tight <- fetwfe:::my_scale(matrix(1 + 2e-12 * alt_rms, ncol = 1L))
	expect_equal(sd(ms_tight[, 1L]), 1, tolerance = 1e-10)

	# 1-row and NA-containing matrices do not error on zero_sd mask.
	expect_no_error(fetwfe:::my_scale(matrix(c(1, 2), nrow = 1L)))
	expect_no_error(fetwfe:::my_scale(matrix(c(1, NA), ncol = 1L)))
})

test_that(".lasso_lambda_max and .bridge_lambda_grid filter constant dust and keep boundary varying columns (#709)", {
	set.seed(7092L)
	n <- 20L
	x_act <- rnorm(n)
	z <- rnorm(n)
	y_z <- rnorm(n)

	# .lasso_lambda_max(): single-column constant 0.7 (20 and 100k rows),
	# portable 0.1+0.2 vs 0.3, and 1e-200 underflow column.
	x_07 <- matrix(rep(0.7, n), ncol = 1L)
	x_nc <- matrix(c(0.1 + 0.2, rep(0.3, n - 1L)), ncol = 1L)
	expect_identical(fetwfe:::.lasso_lambda_max(x_07, y_z), 0)
	expect_identical(
		fetwfe:::.lasso_lambda_max(
			matrix(0.7, nrow = 100000L, ncol = 1L),
			rep(y_z, length.out = 100000L)
		),
		0
	)
	expect_identical(fetwfe:::.lasso_lambda_max(x_nc, y_z), 0)
	expect_identical(
		fetwfe:::.lasso_lambda_max(
			matrix(1e-200 * rep(c(-1, 1), length.out = n), ncol = 1L),
			y_z
		),
		0
	)

	# Paired-column .lasso_lambda_max() with dust-aligned y (higher |cor| with dust than x_act).
	dust_dir_nc <- as.numeric(x_nc[, 1L] - mean(x_nc[, 1L]))
	dust_dir_nc <- dust_dir_nc / sqrt(mean(dust_dir_nc^2))
	y_nc_aligned <- 0.1 * x_act + 5 * dust_dir_nc
	expect_equal(
		fetwfe:::.lasso_lambda_max(cbind(x_act, x_nc[, 1L]), y_nc_aligned),
		fetwfe:::.lasso_lambda_max(matrix(x_act, ncol = 1L), y_nc_aligned),
		tolerance = 1e-12
	)

	# .lasso_lambda_max() boundary controls: tiny-magnitude and large-offset varying columns stay active.
	lmax_z <- fetwfe:::.lasso_lambda_max(matrix(z, ncol = 1L), y_z)
	expect_gt(lmax_z, 0)
	expect_equal(
		fetwfe:::.lasso_lambda_max(matrix(1e-14 * z, ncol = 1L), y_z),
		lmax_z,
		tolerance = 1e-10
	)
	expect_equal(
		fetwfe:::.lasso_lambda_max(matrix(1e10 + z, ncol = 1L), y_z),
		lmax_z,
		tolerance = 1e-5
	)
	expect_equal(
		fetwfe:::.lasso_lambda_max(matrix(1e155 + 1e153 * z, ncol = 1L), y_z),
		lmax_z,
		tolerance = 1e-10
	)
	n_tb <- 100L
	alt_tb <- rep(c(1, -1), length.out = n_tb)
	expect_gt(
		fetwfe:::.lasso_lambda_max(
			matrix(1 + 2e-12 * alt_tb, ncol = 1L),
			alt_tb
		),
		0
	)

	# .bridge_lambda_grid(): large-magnitude near-constant column (sd > 1e-6, .const_cols == TRUE).
	alt_sign <- rep(c(1, -1), length.out = n)
	x_huge_nc <- 1e11 + 1e-5 * alt_sign
	y_huge_aligned <- 0.1 * x_act + 5 * alt_sign
	expect_identical(
		fetwfe:::.bridge_lambda_grid(
			matrix(x_huge_nc, ncol = 1L),
			y_huge_aligned,
			gamma = 0.5,
			nlambda = 5L
		),
		rep(0, 5L)
	)
	expect_equal(
		fetwfe:::.bridge_lambda_grid(
			cbind(x_act, x_huge_nc),
			y_huge_aligned,
			gamma = 0.5,
			nlambda = 5L
		),
		fetwfe:::.bridge_lambda_grid(
			matrix(x_act, ncol = 1L),
			y_huge_aligned,
			gamma = 0.5,
			nlambda = 5L
		),
		tolerance = 1e-12
	)

	# .bridge_lambda_grid() boundary controls: 1e-4-SD unit-scale and 1e10+z varying columns stay active.
	grid_small <- fetwfe:::.bridge_lambda_grid(
		matrix(1e-4 * z, ncol = 1L),
		y_z,
		gamma = 0.5,
		nlambda = 5L
	)
	expect_gt(max(grid_small), 0)

	grid_z <- fetwfe:::.bridge_lambda_grid(
		matrix(z, ncol = 1L),
		y_z,
		gamma = 0.5,
		nlambda = 5L
	)
	grid_large <- fetwfe:::.bridge_lambda_grid(
		matrix(1e10 + z, ncol = 1L),
		y_z,
		gamma = 0.5,
		nlambda = 5L
	)
	expect_equal(grid_large, grid_z, tolerance = 1e-5)

	grid_ovf <- fetwfe:::.bridge_lambda_grid(
		matrix(1e155 + 1e153 * z, ncol = 1L),
		y_z,
		gamma = 0.5,
		nlambda = 5L
	)
	expect_equal(grid_ovf, grid_z, tolerance = 1e-10)

	# Tight-boundary varying column at n = 100 scaled by 1e7 (sd > 1e-6, .const_cols == FALSE).
	grid_tight <- fetwfe:::.bridge_lambda_grid(
		matrix(1e7 * (1 + 2e-12 * alt_tb), ncol = 1L),
		alt_tb,
		gamma = 0.5,
		nlambda = 5L
	)
	expect_gt(max(grid_tight), 0)
})

test_that("estimators are invariant to cohort-constant dust, non-halving, and handle globally near-constant covariates (#709)", {
	# Build baseline staggered panel (N = 20, T = 4, G = 2):
	# units 1..4 in cohort 1 share x = 0.75; units 5..10 in cohort 2 and
	# units 11..20 never-treated have varying x.
	set.seed(7093L)
	N <- 20L
	T_ <- 4L
	units <- paste0("u", seq_len(N))
	x_u_075 <- c(rep(0.75, 4L), rnorm(N - 4L))
	df_base <- expand.grid(
		unit = units,
		time = seq_len(T_),
		stringsAsFactors = FALSE
	)
	u_idx <- match(df_base$unit, units)
	df_base$treat <- ifelse(
		u_idx <= 4L,
		as.integer(df_base$time >= 2L),
		ifelse(u_idx <= 10L, as.integer(df_base$time >= 3L), 0L)
	)
	df_base$x <- x_u_075[u_idx]
	unit_re <- rnorm(N, sd = 0.5)
	df_base$y <- 1 +
		0.5 * df_base$x +
		2.0 * df_base$treat +
		unit_re[u_idx] +
		rnorm(nrow(df_base), sd = 0.5)

	# Multiplicative rescaling holding y fixed:
	# (a) maps cohort 1 from exact-binary 0.75 to Apple-Silicon dust trigger 0.7
	df_07 <- df_base
	df_07$x <- df_base$x * (0.7 / 0.75)

	# (b) maps cohort 1 to 0.3 with one unit at 0.1 + 0.2 (cross-platform trigger)
	x_u_nc <- x_u_075 * (0.3 / 0.75)
	x_u_nc[1L] <- 0.1 + 0.2
	df_nc <- df_base
	df_nc$x <- x_u_nc[u_idx]

	fit_all <- function(dat) {
		common <- list(
			pdata = dat,
			time_var = "time",
			unit_var = "unit",
			treatment = "treat",
			response = "y",
			covs = "x",
			sig_eps_sq = 0.25,
			sig_eps_c_sq = 0.25
		)
		set.seed(709L)
		expect_warning(
			f_et <- do.call(etwfe, c(common, list(add_ridge = TRUE))),
			"Gram matrix",
			fixed = TRUE
		)
		set.seed(709L)
		f_f05 <- do.call(
			fetwfe,
			c(common, list(q = 0.5, add_ridge = TRUE, cv_folds = 3L))
		)
		set.seed(709L)
		f_f1 <- do.call(
			fetwfe,
			c(common, list(q = 1, add_ridge = TRUE, cv_folds = 3L))
		)
		set.seed(709L)
		f_bt <- do.call(
			betwfe,
			c(common, list(add_ridge = TRUE, cv_folds = 3L))
		)
		set.seed(709L)
		f_tw <- do.call(twfeCovs, c(common, list(add_ridge = TRUE)))
		list(
			etwfe = f_et,
			fetwfe_q05 = f_f05,
			fetwfe_q1 = f_f1,
			betwfe = f_bt,
			twfeCovs = f_tw
		)
	}

	res_075 <- fit_all(df_base)
	res_07 <- fit_all(df_07)
	res_nc <- fit_all(df_nc)

	for (nm in names(res_075)) {
		tol_nm <- if (nm == "fetwfe_q1") 1e-4 else 1e-8
		expect_equal(
			res_07[[nm]]$att_hat,
			res_075[[nm]]$att_hat,
			tolerance = tol_nm,
			label = paste(nm, "att_hat 0.7")
		)
		expect_equal(
			res_07[[nm]]$catt_hats,
			res_075[[nm]]$catt_hats,
			tolerance = tol_nm,
			label = paste(nm, "catt_hats 0.7")
		)
		expect_equal(
			res_nc[[nm]]$att_hat,
			res_075[[nm]]$att_hat,
			tolerance = tol_nm,
			label = paste(nm, "att_hat near-const")
		)
		expect_equal(
			res_nc[[nm]]$catt_hats,
			res_075[[nm]]$catt_hats,
			tolerance = tol_nm,
			label = paste(nm, "catt_hats near-const")
		)
	}

	# Guard fetwfe(q = 1) directly against selecting the spurious dust column or
	# exploding beta_hat (tol_nm = 1e-4 accommodates glmnet convergence jitter).
	expect_identical(
		res_07$fetwfe_q1$lambda_star_model_size,
		res_075$fetwfe_q1$lambda_star_model_size
	)
	expect_identical(
		res_nc$fetwfe_q1$lambda_star_model_size,
		res_075$fetwfe_q1$lambda_star_model_size
	)
	expect_lt(max(abs(res_07$fetwfe_q1$beta_hat)), 1e4)
	expect_lt(max(abs(res_nc$fetwfe_q1$beta_hat)), 1e4)

	# generics::augment() .fitted invariance across supported estimators (twfeCovs excluded).
	for (nm in c("etwfe", "fetwfe_q05", "fetwfe_q1", "betwfe")) {
		tol_nm <- if (nm == "fetwfe_q1") 1e-4 else 1e-8
		aug_075 <- generics::augment(res_075[[nm]], data = df_base)
		aug_07 <- generics::augment(res_07[[nm]], data = df_07)
		aug_nc <- generics::augment(res_nc[[nm]], data = df_nc)
		expect_equal(aug_07$.fitted, aug_075$.fitted, tolerance = tol_nm)
		expect_equal(aug_nc$.fitted, aug_075$.fitted, tolerance = tol_nm)
	}

	# #709 comment non-halving regression: changing cohort 1's shared x from 0.75 to 0.7
	# does not halve etwfe(add_ridge = TRUE)'s cohort-1 CATT.
	df_c1_07 <- df_base
	x_u_c1_07 <- x_u_075
	x_u_c1_07[1L:4L] <- 0.7
	df_c1_07$x <- x_u_c1_07[u_idx]
	expect_warning(
		fit_c1_07 <- etwfe(
			pdata = df_c1_07,
			time_var = "time",
			unit_var = "unit",
			treatment = "treat",
			response = "y",
			covs = "x",
			sig_eps_sq = 0.25,
			sig_eps_c_sq = 0.25,
			add_ridge = TRUE
		),
		"Gram matrix",
		fixed = TRUE
	)
	expect_lt(
		abs(fit_c1_07$catt_hats[1L] - res_075$etwfe$catt_hats[1L]),
		0.05
	)

	# Default add_ridge = FALSE synthetic regressions:
	# (a) betwfe(add_ridge = FALSE) scale invariance under 0.7 and portable 0.1+0.2.
	set.seed(709L)
	bt_nr_075 <- betwfe(
		pdata = df_base,
		time_var = "time",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		covs = "x",
		sig_eps_sq = 0.25,
		sig_eps_c_sq = 0.25,
		add_ridge = FALSE,
		cv_folds = 3L
	)
	set.seed(709L)
	bt_nr_07 <- betwfe(
		pdata = df_07,
		time_var = "time",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		covs = "x",
		sig_eps_sq = 0.25,
		sig_eps_c_sq = 0.25,
		add_ridge = FALSE,
		cv_folds = 3L
	)
	set.seed(709L)
	bt_nr_nc <- betwfe(
		pdata = df_nc,
		time_var = "time",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		covs = "x",
		sig_eps_sq = 0.25,
		sig_eps_c_sq = 0.25,
		add_ridge = FALSE,
		cv_folds = 3L
	)
	expect_equal(bt_nr_07$att_hat, bt_nr_075$att_hat, tolerance = 1e-8)
	expect_equal(bt_nr_07$catt_hats, bt_nr_075$catt_hats, tolerance = 1e-8)
	expect_equal(bt_nr_nc$att_hat, bt_nr_075$att_hat, tolerance = 1e-8)
	expect_equal(bt_nr_nc$catt_hats, bt_nr_075$catt_hats, tolerance = 1e-8)

	# (b) fetwfe(q = 1, lambda_selection = "bic", add_ridge = FALSE) on a 1-unit treated cohort.
	coefs_1u <- genCoefs(
		G = 3L,
		T = 5L,
		d = 1L,
		density = 0.5,
		eff_size = 2,
		seed = 5L
	)
	sim_1u <- simulateDataCore(
		N = 12L,
		T = 5L,
		G = 3L,
		d = 1L,
		beta = coefs_1u$beta,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = FALSE,
		gen_ints = TRUE,
		seed = 5L
	)
	# Verify seed 5L produces a 1-unit treated cohort (cohort 3, adopting at t = 4)
	# and zero treatment-covariate interaction columns (c3_t4, c3_t5) in sim_1u$X.
	expect_identical(unname(as.integer(sim_1u$assignments[4L])), 1L)
	expect_identical(
		max(abs(sim_1u$X[, c(ncol(sim_1u$X) - 1L, ncol(sim_1u$X))])),
		0
	)

	pd_1u <- sim_1u$pdata
	pd_1u_sc <- pd_1u
	pd_1u_sc$cov1 <- pd_1u$cov1 * 1e-6

	fit_1u <- fetwfe(
		pdata = pd_1u,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = "cov1",
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		q = 1,
		lambda_selection = "bic",
		add_ridge = FALSE
	)
	fit_1u_sc <- fetwfe(
		pdata = pd_1u_sc,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = "cov1",
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		q = 1,
		lambda_selection = "bic",
		add_ridge = FALSE
	)

	# Top-level fit$treat_int_inds indexes internal$X_ints; cohort 3 (adopting at
	# t = 4 with T = 5, d = 1) owns the last two interaction columns (c3_t4, c3_t5).
	ti_mat <- fit_1u$internal$X_ints[, fit_1u$treat_int_inds, drop = FALSE]
	ti_1u <- ti_mat[, c(ncol(ti_mat) - 1L, ncol(ti_mat)), drop = FALSE]
	expect_identical(ncol(ti_1u), 2L)
	expect_identical(max(abs(ti_1u)), 0)
	expect_lt(max(abs(fit_1u$beta_hat)), 1e4)
	expect_equal(fit_1u_sc$att_hat, fit_1u$att_hat, tolerance = 1e-4)
	expect_identical(
		fit_1u_sc$lambda_star_model_size,
		fit_1u$lambda_star_model_size
	)

	# Globally near-constant covariate (bypasses processCovs() and hits my_scale()).
	df_gnc <- df_base
	x_u_gnc <- c(0.1 + 0.2, rep(0.3, N - 1L))
	df_gnc$x <- x_u_gnc[u_idx]
	df_gnc$y <- 1 +
		2.0 * df_gnc$treat +
		unit_re[u_idx] +
		rnorm(nrow(df_gnc), sd = 0.2)

	G_idx <- 2L
	expect_warning(
		et_gnc <- etwfe(
			pdata = df_gnc,
			time_var = "time",
			unit_var = "unit",
			treatment = "treat",
			response = "y",
			covs = "x",
			sig_eps_sq = 0.25,
			sig_eps_c_sq = 0.25,
			add_ridge = TRUE
		),
		"Gram matrix",
		fixed = TRUE
	)
	expect_warning(
		tw_gnc <- twfeCovs(
			pdata = df_gnc,
			time_var = "time",
			unit_var = "unit",
			treatment = "treat",
			response = "y",
			covs = "x",
			sig_eps_sq = 0.25,
			sig_eps_c_sq = 0.25,
			add_ridge = TRUE
		),
		"Gram matrix",
		fixed = TRUE
	)
	expect_equal(
		unname(et_gnc$beta_hat[G_idx + T_]),
		0,
		tolerance = 1e-12
	)
	expect_lt(abs(et_gnc$att_hat - 2.0), 0.2)
	expect_equal(
		unname(tw_gnc$beta_hat[G_idx + T_]),
		0,
		tolerance = 1e-12
	)
	expect_error(
		twfeCovs(
			pdata = df_gnc,
			time_var = "time",
			unit_var = "unit",
			treatment = "treat",
			response = "y",
			covs = "x",
			sig_eps_sq = 0.25,
			sig_eps_c_sq = 0.25,
			add_ridge = FALSE
		),
		"rank-deficient",
		fixed = TRUE
	)
})
