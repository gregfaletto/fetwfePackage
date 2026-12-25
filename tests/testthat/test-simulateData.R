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

test_that("simulateData (with interactions) returns expected output", {
	N <- 30
	T_val <- 6
	R_val <- 5
	d_val <- 4
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	p_int <- compute_p_int(T_val, R_val, d_val)
	beta_int <- rnorm(p_int)

	obj <- list(beta = beta_int, G = R_val, T = T_val, d = d_val, seed = 843)
	class(obj) <- "FETWFE_coefs"

	res <- obj |>
		simulateData(
			N = N,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			seed = 843
		)

	expected_names <- c(
		"pdata",
		"X",
		"y",
		"covs",
		"time_var",
		"unit_var",
		"treatment",
		"response",
		"coefs",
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

test_that("simulateData is reproducible with same seed", {
	N <- 30
	T_val <- 6
	R_val <- 5
	d_val <- 4
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5

	coefs_obj <- genCoefs(
		G = R_val,
		T = T_val,
		d = d_val,
		density = 0.1,
		eff_size = 2,
		seed = 456
	)

	res1 <- coefs_obj |>
		simulateData(
			N = N,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			seed = 456
		)
	res2 <- coefs_obj |>
		simulateData(
			N = N,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			seed = 456
		)

	expect_equal(res1$X, res2$X)
	expect_equal(res1$y, res2$y)
	expect_equal(res1$first_inds, res2$first_inds)
	expect_equal(res1$assignments, res2$assignments)
	expect_equal(res1$indep_counts, res2$indep_counts)
})

test_that("simulateData errors when beta has wrong length", {
	N <- 30
	T_val <- 6
	R_val <- 5
	d_val <- 4
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	p_int <- compute_p_int(T_val, R_val, d_val)
	beta_wrong <- rnorm(p_int - 1)

	bad_coefs <- list(
		beta = beta_wrong,
		G = R_val,
		T = T_val,
		d = d_val,
		seed = 123
	)
	class(bad_coefs) <- "FETWFE_coefs"

	expect_error(
		simulateData(
			coefs_obj = bad_coefs,
			N = N,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			seed = 123
		),
		"length\\(beta\\)"
	)
})

test_that("Output from simulateData can be piped into fetwfeWithSimulatedData (with covariates)", {
	coefs_obj <- genCoefs(
		G = 5,
		T = 6,
		d = 4,
		density = 0.1,
		eff_size = 2,
		seed = 123
	)
	sim_data <- coefs_obj |>
		simulateData(N = 30, sig_eps_sq = 5, sig_eps_c_sq = 5, seed = 123)
	result <- sim_data |> fetwfeWithSimulatedData(lambda_selection = "bic")
	expect_type(result, "list")
	expect_true("att_hat" %in% names(result))
})

# d = 0 case.
test_that("Output from simulateData can be piped into fetwfeWithSimulatedData (no covariates)", {
	coefs_obj <- genCoefs(
		G = 5,
		T = 6,
		d = 0,
		density = 0.1,
		eff_size = 2,
		seed = 123
	)
	sim_data <- coefs_obj |>
		simulateData(N = 30, sig_eps_sq = 5, sig_eps_c_sq = 5, seed = 123)
	result <- sim_data |> fetwfeWithSimulatedData(lambda_selection = "bic")
	expect_type(result, "list")
	expect_true("att_hat" %in% names(result))
})

test_that("Covariates are uniformly bounded when distribution = 'uniform'", {
	N <- 30
	T_val <- 6
	R_val <- 5
	d_val <- 4
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	coefs_obj <- genCoefs(
		G = R_val,
		T = T_val,
		d = d_val,
		density = 0.1,
		eff_size = 2,
		seed = 123
	)

	sim_data <- coefs_obj |>
		simulateData(
			N = N,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			distribution = "uniform",
			seed = 123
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
	N <- 30
	T_val <- 4
	R_val <- 3
	d_val <- 5
	sig_eps_sq <- 2
	sig_eps_c_sq <- 2
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)

	coefs_obj <- genCoefs(
		G = R_val,
		T = T_val,
		d = d_val,
		density = 0.1,
		eff_size = 2,
		seed = 456
	)

	sim_data <- coefs_obj |>
		simulateData(
			N = N,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			distribution = "gaussian",
			seed = 456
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

test_that("simulateData errors when R >= T", {
	N <- 30
	T_val <- 5
	R_val <- 5
	d_val <- 2
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	obj <- list(beta = beta, G = R_val, T = T_val, d = d_val, seed = 123)
	class(obj) <- "FETWFE_coefs"

	expect_error(
		simulateData(
			coefs_obj = obj,
			N = N,
			sig_eps_sq = 5,
			sig_eps_c_sq = 2,
			seed = 123
		),
		regexp = "G <= T - 1"
	)
})

test_that("simulateData accepts T = 2 (2x2) and errors only when T < 2", {
	N <- 30
	T_val <- 2
	R_val <- 1
	d_val <- 2
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	obj <- list(beta = beta, G = R_val, T = T_val, d = d_val, seed = 123)
	class(obj) <- "FETWFE_coefs"

	sim <- simulateData(
		coefs_obj = obj,
		N = N,
		sig_eps_sq = 5,
		sig_eps_c_sq = 2,
		seed = 123
	)
	expect_equal(sim$T, 2)
	expect_equal(sim$G, 1)
	expect_s3_class(sim$pdata, "data.frame")

	obj1 <- obj
	obj1$T <- 1
	expect_error(
		simulateData(
			coefs_obj = obj1,
			N = N,
			sig_eps_sq = 5,
			sig_eps_c_sq = 2,
			seed = 123
		)
	)
})

test_that("simulateData errors when N < R", {
	N <- 3
	T_val <- 5
	R_val <- 4
	d_val <- 2
	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	p_expected <- compute_p_int(T_val, R_val, d_val)
	beta <- rnorm(p_expected)

	obj <- list(beta = beta, G = R_val, T = T_val, d = d_val, seed = 123)
	class(obj) <- "FETWFE_coefs"

	expect_error(
		simulateData(
			coefs_obj = obj,
			N = N,
			sig_eps_sq = 5,
			sig_eps_c_sq = 2,
			seed = 123
		),
		regexp = "N >= G"
	)
})

test_that("print.FETWFE_simulated summarizes instead of dumping (#84 item 13)", {
	coefs <- genCoefs(
		G = 2,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 4,
		seed = 42
	)
	sim <- simulateData(
		coefs,
		N = 20,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 42
	)
	expect_s3_class(sim, "FETWFE_simulated")

	out <- capture.output(print(sim))

	expect_lt(length(out), 6)

	expect_true(any(grepl("N = 20", out)))
	expect_true(any(grepl("T = 5", out)))
	expect_true(any(grepl("G = 2", out)))
	expect_true(any(grepl("d = 2", out)))

	expect_true(any(grepl("never-treated", out)))
	expect_true(any(grepl("cohort 1", out)))
	expect_true(any(grepl("cohort 2", out)))

	expect_false(any(grepl("\\$pdata", out)))
	expect_false(any(grepl("\\$X", out)))
	expect_false(any(grepl("Levels:", out)))
})

test_that("simulateData accepts sig_eps_c_sq = 0 (#109 Case 2)", {
	coefs <- genCoefs(
		G = 2,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 109
	)
	sim <- simulateData(
		coefs,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0,
		seed = 109
	)
	expect_s3_class(sim, "FETWFE_simulated")
	expect_equal(sim$sig_eps_c_sq, 0)
	expect_true(all(is.finite(sim$y)))
})

test_that("simulateData still rejects negative sig_eps_c_sq (#109 Case 2)", {
	coefs <- genCoefs(
		G = 2,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 109
	)
	expect_error(
		simulateData(
			coefs,
			N = 40,
			sig_eps_sq = 1,
			sig_eps_c_sq = -0.1,
			seed = 109
		),
		"non-negative"
	)
})
