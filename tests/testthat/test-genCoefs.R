library(testthat)
library(fetwfe)

compute_num_treats <- function(T, R) {
	T * R - (R * (R + 1)) / 2
}

compute_p <- function(T, R, d) {
	num_treats <- compute_num_treats(T, R)
	R + (T - 1) + d + d * R + d * (T - 1) + num_treats + num_treats * d
}

test_that("genCoefs returns expected output structure", {
	res <- genCoefs(
		G = 5,
		T = 30,
		d = 12,
		density = 0.1,
		eff_size = 2,
		seed = 222
	)

	expect_type(res, "list")
	expect_true("beta" %in% names(res))
	expect_true("R" %in% names(res))
	expect_true("T" %in% names(res))
	expect_true("d" %in% names(res))
	expect_true("seed" %in% names(res))

	expect_true(is.numeric(res$beta))
	expect_true(is.numeric(res$R))
	expect_true(is.numeric(res$T))
	expect_true(is.numeric(res$d))
	expect_true(is.numeric(res$seed))

	expect_equal(res$R, 5)
	expect_equal(res$T, 30)
	expect_equal(res$d, 12)
	expect_equal(res$seed, 222)

	expect_equal(class(res), "FETWFE_coefs")
})

test_that("genCoefs returns beta of correct length", {
	R <- 5
	T <- 30
	d <- 12
	expected_length <- compute_p(T, R, d)

	res <- genCoefs(G = R, T = T, d = d, density = 0.1, eff_size = 2)
	expect_equal(length(res$beta), expected_length)
})

test_that("genCoefs is reproducible with the same seed", {
	res1 <- genCoefs(
		G = 5,
		T = 30,
		density = 0.1,
		eff_size = 2,
		d = 12,
		seed = 123
	)

	res2 <- genCoefs(
		G = 5,
		T = 30,
		density = 0.1,
		eff_size = 2,
		d = 12,
		seed = 123
	)

	expect_equal(res1$beta, res2$beta)
})

test_that("beta from genCoefs is a valid input for simulateData", {
	R <- 5
	T <- 30
	d <- 12
	res_coefs <- genCoefs(G = R, T = T, d = d, density = 0.1, eff_size = 2)

	N <- 120
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5

	# Ambient RNG (seed = NA suppresses the seed = NULL warning; values unchecked).
	sim_data <- res_coefs |>
		simulateData(
			N = N,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			seed = NA
		)

	expect_type(sim_data, "list")
	expected_names <- c("pdata", "X", "y", "coefs", "N", "T", "R", "d", "p")
	for (nm in expected_names) {
		expect_true(nm %in% names(sim_data))
	}

	expect_equal(sim_data$p, compute_p(T, R, d))
})

test_that("simulateData and fetwfe work when d = 0", {
	N <- 120
	T_val <- 30
	R_val <- 5
	d_val <- 0
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5

	num_treats <- T_val * R_val - (R_val * (R_val + 1)) / 2
	expected_p <- R_val + (T_val - 1) + num_treats

	coefs <- genCoefs(
		G = R_val,
		T = T_val,
		density = 0.1,
		eff_size = 2,
		d = d_val,
		seed = 123
	)

	sim_data <- coefs |>
		simulateData(
			N = N,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			seed = 123
		)

	expect_equal(length(sim_data$covs), 0)

	expect_equal(dim(sim_data$X), c(N * T_val, expected_p))

	result <- sim_data |>
		fetwfeWithSimulatedData(
			lambda_selection = "bic",
			verbose = FALSE
		)

	expect_equal(result$d, 0)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
})


test_that("genCoefs errors when T < 2", {
	expect_error(
		genCoefs(G = 1, T = 1, density = 0.1, eff_size = 2, d = 12),
		regexp = "T must be a numeric value greater than or equal to 2"
	)
})

test_that("genCoefs accepts T = 2 (2x2) at G = 1", {
	coefs <- genCoefs(
		G = 1,
		T = 2,
		density = 0.5,
		eff_size = 2,
		d = 2,
		seed = 1
	)
	expect_s3_class(coefs, "FETWFE_coefs")
	expect_equal(coefs$G, 1)
	expect_equal(coefs$T, 2)
})

test_that("genCoefs generates a single-cohort (G = 1) coefficient vector", {
	coefs <- genCoefs(G = 1, T = 30, density = 0.1, eff_size = 2, d = 12)
	expect_s3_class(coefs, "FETWFE_coefs")
	expect_equal(coefs$G, 1)
	tes <- getTes(coefs)
	expect_length(tes$actual_cohort_tes, 1L)
	expect_equal(tes$att_true, tes$actual_cohort_tes[1])
})

test_that("genCoefs errors when R > T - 1", {
	expect_error(
		genCoefs(G = 30, T = 30, density = 0.1, eff_size = 2, d = 12),
		regexp = "G must be less than or equal to T - 1"
	)
})

test_that("genCoefs errors when d is negative", {
	expect_error(
		genCoefs(G = 5, T = 30, density = 0.1, eff_size = 2, d = -1),
		regexp = "d must be a non-negative numeric value"
	)
})

test_that("genCoefs errors when density is outside (0, 1]", {
	expect_error(
		genCoefs(G = 5, T = 30, density = -0.1, eff_size = 2, d = 12),
		regexp = "density must be"
	)
	expect_error(
		genCoefs(G = 5, T = 30, density = 0, eff_size = 2, d = 12),
		regexp = "density must be"
	)
	expect_error(
		genCoefs(G = 5, T = 30, density = 1.1, eff_size = 2, d = 12),
		regexp = "density must be"
	)
})

test_that("genCoefs accepts density = 1 (fully dense, non-sparse truth)", {
	expect_no_error(
		res <- genCoefs(G = 5, T = 30, density = 1, eff_size = 2, d = 12)
	)
	expect_true(all(res$theta != 0))
})

test_that("genCoefs errors when eff_size is not numeric", {
	expect_error(
		genCoefs(G = 5, T = 30, density = 0.1, eff_size = "2", d = 12),
		regexp = "eff_size must be a numeric value"
	)
})

test_that("print.FETWFE_coefs summarizes instead of dumping (#84 item 13)", {
	coefs <- genCoefs(
		G = 2,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 4,
		seed = 42
	)
	expect_s3_class(coefs, "FETWFE_coefs")

	out <- capture.output(print(coefs))

	expect_lt(length(out), 6)

	expect_true(any(grepl("G = 2", out)))
	expect_true(any(grepl("T = 5", out)))
	expect_true(any(grepl("d = 2", out)))

	expect_true(any(grepl("beta length", out)))
	expect_true(any(grepl("theta nonzeros", out)))

	expect_true(any(grepl("seed: 42", out)))

	expect_false(any(grepl("\\[1\\]", out))) # vector-print signature
})

test_that("print.FETWFE_coefs handles seed = NULL cleanly (#84 item 13)", {
	coefs <- genCoefs(G = 2, T = 5, d = 2, density = 0.5, eff_size = 4)
	expect_s3_class(coefs, "FETWFE_coefs")
	expect_null(coefs$seed)

	out <- capture.output(print(coefs))
	expect_true(any(grepl("seed: <none>", out, fixed = TRUE)))
})
