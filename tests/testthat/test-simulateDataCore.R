library(testthat)
library(fetwfe)

compute_num_treats <- function(T, R) {
	T * R - (R * (R + 1)) / 2
}

compute_p_int <- function(T, R, d) {
	num_treats <- compute_num_treats(T, R)
	R + (T - 1) + d + d * R + d * (T - 1) + num_treats + num_treats * d
}

compute_p_no_int <- function(T, R, d) {
	num_treats <- compute_num_treats(T, R)
	R + (T - 1) + d + num_treats
}

test_that("simulateDataCore (with interactions) returns expected output", {
	N <- 120
	T_val <- 30
	R_val <- 5
	d_val <- 12
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	p_int <- compute_p_int(T_val, R_val, d_val)
	beta_int <- rnorm(p_int)

	res <- simulateDataCore(
		N = N,
		T = T_val,
		G = R_val,
		d = d_val,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		beta = beta_int,
		seed = 123,
		gen_ints = TRUE
	)

	expected_names <- c(
		"X",
		"y",
		"coefs",
		"covs",
		"first_inds",
		"N_UNTREATED",
		"assignments",
		"indep_counts",
		"p",
		"N",
		"T",
		"R",
		"d",
		"sig_eps_sq",
		"sig_eps_c_sq"
	)
	for (nm in expected_names) {
		expect_true(nm %in% names(res))
	}

	expect_equal(dim(res$X), c(N * T_val, p_int))
	expect_equal(length(res$y), N * T_val)
})

test_that("simulateDataCore (without interactions) returns expected output", {
	N <- 120
	T_val <- 30
	R_val <- 5
	d_val <- 12
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	p_no_int <- compute_p_no_int(T_val, R_val, d_val)

	p_int <- compute_p_int(T_val, R_val, d_val)
	beta_int <- rnorm(p_int)

	res <- simulateDataCore(
		N,
		T_val,
		R_val,
		d_val,
		sig_eps_sq,
		sig_eps_c_sq,
		beta_int,
		seed = 123,
		gen_ints = FALSE
	)

	expect_equal(dim(res$X), c(N * T_val, p_no_int))
	expect_equal(length(res$y), N * T_val)
	expect_equal(res$p, p_no_int)
})

test_that("simulateDataCore is reproducible with same seed", {
	N <- 120
	T_val <- 30
	R_val <- 5
	d_val <- 12
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	p_no_int <- compute_p_no_int(T_val, R_val, d_val)

	p_int <- compute_p_int(T_val, R_val, d_val)
	beta_int <- rnorm(p_int)

	res1 <- simulateDataCore(
		N,
		T_val,
		R_val,
		d_val,
		sig_eps_sq,
		sig_eps_c_sq,
		beta_int,
		seed = 456,
		gen_ints = FALSE
	)
	res2 <- simulateDataCore(
		N,
		T_val,
		R_val,
		d_val,
		sig_eps_sq,
		sig_eps_c_sq,
		beta_int,
		seed = 456,
		gen_ints = FALSE
	)

	expect_equal(res1$X, res2$X)
	expect_equal(res1$y, res2$y)
	expect_equal(res1$first_inds, res2$first_inds)
	expect_equal(res1$assignments, res2$assignments)
	expect_equal(res1$indep_counts, res2$indep_counts)
	expect_equal(res1$actual_cohort_tes, res2$actual_cohort_tes)
	expect_equal(res1$att_true, res2$att_true)
})

test_that("simulateDataCore errors when beta has wrong length (with interactions)", {
	N <- 120
	T_val <- 30
	R_val <- 5
	d_val <- 12
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	p_int <- compute_p_int(T_val, R_val, d_val)
	beta_wrong <- rnorm(p_int - 1)

	expect_error(
		simulateDataCore(
			N,
			T_val,
			R_val,
			d_val,
			sig_eps_sq,
			sig_eps_c_sq,
			beta_wrong,
			seed = 123,
			gen_ints = TRUE
		),
		"length\\(beta\\) must be"
	)
})

test_that("simulateDataCore errors when beta has wrong length (without interactions)", {
	N <- 120
	T_val <- 30
	R_val <- 5
	d_val <- 12
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	p_no_int <- compute_p_no_int(T_val, R_val, d_val)
	beta_wrong <- rnorm(p_no_int + 2)

	expect_error(
		simulateDataCore(
			N,
			T_val,
			R_val,
			d_val,
			sig_eps_sq,
			sig_eps_c_sq,
			beta_wrong,
			seed = 123,
			gen_ints = FALSE
		),
		"length\\(beta\\) must be"
	)
})

test_that("simulateDataCore returns non-missing X and y", {
	N <- 120
	T_val <- 30
	R_val <- 5
	d_val <- 12
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	p_no_int <- compute_p_no_int(T_val, R_val, d_val)

	p_int <- compute_p_int(T_val, R_val, d_val)
	beta_int <- rnorm(p_int)

	res <- simulateDataCore(
		N,
		T_val,
		R_val,
		d_val,
		sig_eps_sq,
		sig_eps_c_sq,
		beta_int,
		seed = 789,
		gen_ints = FALSE
	)
	expect_true(all(!is.na(res$X)))
	expect_true(all(!is.na(res$y)))
})

test_that("Covariates are uniformly bounded when distribution = 'uniform'", {
	N <- 120
	T_val <- 30
	R_val <- 5
	d_val <- 12
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	sim_data <- simulateDataCore(
		N,
		T_val,
		R_val,
		d_val,
		sig_eps_sq,
		sig_eps_c_sq,
		beta,
		seed = 123,
		gen_ints = FALSE,
		distribution = "uniform"
	)

	# Covariates follow cohort and time FEs.
	base_cols <- R_val + (T_val - 1)
	cov_cols <- seq(from = base_cols + 1, to = base_cols + d_val)
	covariates <- sim_data$X[, cov_cols, drop = FALSE]

	a <- sqrt(3)
	expect_true(all(covariates >= -a - 1e-6))
	expect_true(all(covariates <= a + 1e-6))
})

test_that("Covariates are constant over time within each unit", {
	N <- 50
	T_val <- 20
	R_val <- 3
	d_val <- 5
	sig_eps_sq <- 2
	sig_eps_c_sq <- 2
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	sim_data <- simulateDataCore(
		N,
		T_val,
		R_val,
		d_val,
		sig_eps_sq,
		sig_eps_c_sq,
		beta,
		seed = 456,
		gen_ints = FALSE,
		distribution = "gaussian"
	)

	base_cols <- R_val + (T_val - 1)
	cov_cols <- seq(from = base_cols + 1, to = base_cols + d_val)
	covariates <- sim_data$X[, cov_cols, drop = FALSE]

	X_long_mat <- matrix(NA, nrow = N, ncol = d_val)
	for (i in 1:N) {
		rows <- ((i - 1) * T_val + 1):(i * T_val)
		X_long_mat[i, ] <- apply(
			covariates[rows, , drop = FALSE],
			2,
			function(x) {
				x[1]
			}
		)
		for (j in 1:d_val) {
			expect_equal(covariates[rows, j], rep(X_long_mat[i, j], T_val))
		}
	}
})

test_that("Output from simulateDataCore can be passed to fetwfe() (gaussian covariates, no interactions)", {
	N <- 30
	T_val <- 10
	R_val <- 2
	d_val <- 2
	sig_eps_sq <- 1
	sig_eps_c_sq <- 1
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	sim_data <- simulateDataCore(
		N,
		T_val,
		R_val,
		d_val,
		sig_eps_sq,
		sig_eps_c_sq,
		beta,
		seed = 789,
		gen_ints = FALSE,
		distribution = "gaussian"
	)

	result <- fetwfe(
		pdata = sim_data$pdata,
		time_var = sim_data$time_var,
		unit_var = sim_data$unit_var,
		treatment = sim_data$treatment,
		covs = sim_data$covs,
		response = sim_data$response,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		lambda_selection = "bic",
		verbose = FALSE
	)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
})

# d = 0 case.
test_that("Output from simulateDataCore can be passed to fetwfe() (no covariates)", {
	N <- 30
	T_val <- 10
	R_val <- 2
	d_val <- 0
	sig_eps_sq <- 1
	sig_eps_c_sq <- 1
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	sim_data <- simulateDataCore(
		N,
		T_val,
		R_val,
		d_val,
		sig_eps_sq,
		sig_eps_c_sq,
		beta,
		seed = 789,
		gen_ints = TRUE,
		distribution = "uniform"
	)

	result <- fetwfe(
		pdata = sim_data$pdata,
		time_var = sim_data$time_var,
		unit_var = sim_data$unit_var,
		treatment = sim_data$treatment,
		covs = sim_data$covs,
		response = sim_data$response,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		lambda_selection = "bic",
		verbose = FALSE
	)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
})

test_that("simulateDataCore errors when R >= T", {
	N <- 30
	T_val <- 5
	R_val <- 5
	d_val <- 2
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	expect_error(
		simulateDataCore(
			N,
			T_val,
			R_val,
			d_val,
			1,
			1,
			beta,
			seed = 123,
			gen_ints = FALSE,
			distribution = "gaussian"
		),
		regexp = "G <= T - 1"
	)
})

test_that("simulateDataCore accepts T = 2 (2x2) and errors only when T < 2", {
	N <- 30
	T_val <- 2
	R_val <- 1
	d_val <- 2
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	sim <- simulateDataCore(
		N,
		T_val,
		R_val,
		d_val,
		1,
		1,
		beta,
		seed = 123,
		gen_ints = FALSE,
		distribution = "gaussian"
	)
	expect_equal(sim$T, 2)
	expect_equal(sim$G, 1)
	expect_s3_class(sim$pdata, "data.frame")

	expect_error(
		simulateDataCore(
			N,
			1,
			R_val,
			d_val,
			1,
			1,
			beta,
			seed = 123,
			gen_ints = FALSE,
			distribution = "gaussian"
		)
	)
})

test_that("simulateDataCore errors when N < R", {
	N <- 3
	T_val <- 5
	R_val <- 4
	d_val <- 2
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	expect_error(
		simulateDataCore(
			N,
			T_val,
			R_val,
			d_val,
			1,
			1,
			beta,
			seed = 123,
			gen_ints = FALSE,
			distribution = "gaussian"
		),
		regexp = "N >= G"
	)
})

test_that("Input from genCoefsCore() works", {
	N <- 30
	T_val <- 3
	R_val <- 2
	d_val <- 2
	sig_eps_sq <- 1
	sig_eps_c_sq <- 1
	density = 0.2
	eff_size <- 1

	res <- genCoefsCore(
		G = R_val,
		T = T_val,
		d = d_val,
		density = density,
		eff_size = eff_size
	)

	p_int <- compute_p_int(T = T_val, R = R_val, d = d_val)

	expect_equal(p_int, length(res$beta))

	sim_data <- simulateDataCore(
		N = N,
		T = T_val,
		G = R_val,
		d = d_val,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		beta = res$beta,
		gen_ints = TRUE,
		seed = 789
	)

	expected_names <- c(
		"X",
		"y",
		"coefs",
		"covs",
		"first_inds",
		"N_UNTREATED",
		"assignments",
		"indep_counts",
		"p",
		"N",
		"T",
		"R",
		"d",
		"sig_eps_sq",
		"sig_eps_c_sq"
	)
	for (nm in expected_names) {
		expect_true(nm %in% names(sim_data))
	}

	expect_equal(nrow(sim_data$X), N * T_val)
	expect_equal(ncol(sim_data$X), p_int)
	expect_equal(length(sim_data$y), N * T_val)
})
