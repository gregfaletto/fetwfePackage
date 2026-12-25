library(testthat)
library(fetwfe)

compute_num_treats <- function(T, R) {
	T * R - (R * (R + 1)) / 2
}

compute_p <- function(T, R, d) {
	num_treats <- compute_num_treats(T, R)
	R + (T - 1) + d + d * R + d * (T - 1) + num_treats + num_treats * d
}

test_that("genCoefsCore returns expected output structure", {
	res <- genCoefsCore(G = 5, T = 30, d = 12, density = 0.1, eff_size = 2)

	expect_type(res, "list")
	expect_true("beta" %in% names(res))
	expect_true("theta" %in% names(res))

	expect_true(is.numeric(res$beta))
	expect_true(is.numeric(res$theta))
})

test_that("genCoefsCore returns beta and theta of correct length", {
	R <- 5
	T <- 30
	d <- 12
	expected_length <- compute_p(T, R, d)

	res <- genCoefsCore(G = R, T = T, d = d, density = 0.1, eff_size = 2)
	expect_equal(length(res$beta), expected_length)
	expect_equal(length(res$theta), expected_length)
})

test_that("genCoefsCore is reproducible with the same seed", {
	res1 <- genCoefsCore(
		G = 5,
		T = 30,
		density = 0.1,
		eff_size = 2,
		d = 12,
		seed = 123
	)

	res2 <- genCoefsCore(
		G = 5,
		T = 30,
		density = 0.1,
		eff_size = 2,
		d = 12,
		seed = 123
	)

	expect_equal(res1$beta, res2$beta)
	expect_equal(res1$theta, res2$theta)
})

test_that("beta from genCoefsCore is a valid input for simulateDataCore", {
	R <- 5
	T <- 30
	d <- 12
	res_coefs <- genCoefsCore(G = R, T = T, d = d, density = 0.1, eff_size = 2)

	N <- 120
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5

	sim_data <- simulateDataCore(
		N = N,
		T = T,
		G = R,
		d = d,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		beta = res_coefs$beta,
		seed = 123,
		gen_ints = TRUE
	)

	expect_type(sim_data, "list")
	expected_names <- c("pdata", "X", "y", "coefs", "N", "T", "R", "d", "p")
	for (nm in expected_names) {
		expect_true(nm %in% names(sim_data))
	}

	expect_equal(sim_data$p, compute_p(T, R, d))
})

test_that("genCoefsCore produces theta with approximately correct sparsity", {
	R <- 5
	T <- 30
	d <- 12
	density <- 0.1
	res <- genCoefsCore(G = R, T = T, d = d, density = density, eff_size = 2)
	theta <- res$theta
	total <- length(theta)
	nonzero <- sum(theta != 0)
	prop_nonzero <- nonzero / total

	expect_true(abs(prop_nonzero - density) < 0.03)
})

test_that("simulateDataCore and fetwfe work when d = 0", {
	N <- 120
	T_val <- 30
	R_val <- 5
	d_val <- 0
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5

	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	expected_p <- R_val + (T_val - 1) + num_treats

	coefs <- genCoefsCore(
		G = R_val,
		T = T_val,
		density = 0.1,
		eff_size = 2,
		d = d_val
	)

	sim_data <- simulateDataCore(
		N = N,
		T = T_val,
		G = R_val,
		d = d_val,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		beta = coefs$beta,
		seed = 123,
		gen_ints = FALSE
	)

	expect_equal(length(sim_data$cov_names), 0)

	expect_equal(dim(sim_data$X), c(N * T_val, expected_p))

	result <- fetwfe(
		pdata = sim_data$pdata,
		time_var = sim_data$time_var,
		unit_var = sim_data$unit_var,
		treatment = sim_data$treatment,
		covs = sim_data$cov_names, # should be empty
		response = sim_data$response,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		lambda_selection = "bic",
		verbose = FALSE
	)

	expect_equal(result$d, 0)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
})

test_that("genCoefsCore errors when T < 2", {
	expect_error(
		genCoefsCore(G = 1, T = 1, density = 0.1, eff_size = 2, d = 12),
		regexp = "T must be a numeric value greater than or equal to 2"
	)
})

test_that("genCoefsCore accepts T = 2 (2x2) at G = 1", {
	core <- genCoefsCore(G = 1, T = 2, density = 0.5, eff_size = 2, d = 2)
	expect_type(core, "list")
	expect_true(all(c("beta", "theta") %in% names(core)))
})

test_that("genCoefsCore generates a single-cohort (G = 1) coefficient vector", {
	core <- genCoefsCore(G = 1, T = 30, density = 0.1, eff_size = 2, d = 12)
	expect_type(core, "list")
	expect_true(all(c("beta", "theta") %in% names(core)))
	num_treats <- getNumTreats(G = 1, T = 30)
	expect_length(
		core$beta,
		getP(G = 1, T = 30, d = 12, num_treats = num_treats)
	)
})

test_that("genCoefsCore errors when R > T - 1", {
	expect_error(
		genCoefsCore(G = 30, T = 30, density = 0.1, eff_size = 2, d = 12),
		regexp = "G must be less than or equal to T - 1"
	)
})

test_that("genCoefsCore errors when d is negative", {
	expect_error(
		genCoefsCore(G = 5, T = 30, density = 0.1, eff_size = 2, d = -1),
		regexp = "d must be a non-negative numeric value"
	)
})

test_that("genCoefsCore errors when density is outside (0, 1]", {
	expect_error(
		genCoefsCore(G = 5, T = 30, density = -0.1, eff_size = 2, d = 12),
		regexp = "density must be"
	)
	expect_error(
		genCoefsCore(G = 5, T = 30, density = 0, eff_size = 2, d = 12),
		regexp = "density must be"
	)
	expect_error(
		genCoefsCore(G = 5, T = 30, density = 1.1, eff_size = 2, d = 12),
		regexp = "density must be"
	)
})

test_that("genCoefsCore accepts density = 1 (fully dense, non-sparse truth)", {
	expect_no_error(
		res <- genCoefsCore(G = 5, T = 30, density = 1, eff_size = 2, d = 12)
	)
	expect_true(all(res$theta != 0))
})

test_that("genCoefsCore errors when eff_size is not numeric", {
	expect_error(
		genCoefsCore(G = 5, T = 30, density = 0.1, eff_size = "2", d = 12),
		regexp = "eff_size must be a numeric value"
	)
})
