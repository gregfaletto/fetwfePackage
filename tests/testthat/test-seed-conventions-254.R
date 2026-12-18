library(testthat)
library(fetwfe)

# RNG conventions: getTes() preserves caller .Random.seed (on non-marginal
# DGPs); genCoefs()/genCoefsCore()/simulateDataCore() accept seed = NA.

# Non-marginal DGP forces .expected_cohort_probs() (marginal would be vacuous).
coefs_nm <- genCoefs(
	G = 3,
	T = 5,
	d = 2,
	density = 0.5,
	eff_size = 2,
	assignment_type = "multinomial",
	seed = 42
)

test_that("getTes() att_true matches on the non-marginal fixture", {
	expect_equal(getTes(coefs_nm)$att_true, 1.822751, tolerance = 1e-6)
})

test_that("getTes() does not perturb the caller's RNG (seeded caller)", {
	set.seed(1)
	before <- .Random.seed
	invisible(getTes(coefs_nm))
	expect_identical(.Random.seed, before)
})

test_that("getTes() runs on an NA-seed coefs object and preserves the RNG", {
	coefs_na <- coefs_nm
	coefs_na$seed <- NA

	expect_no_error(getTes(coefs_na))

	set.seed(7)
	before <- .Random.seed
	invisible(getTes(coefs_na))
	expect_identical(.Random.seed, before)
})

test_that("getTes() runs on a freshly genCoefs(seed = NA) non-marginal coefs", {
	expect_no_error(
		getTes(genCoefs(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			assignment_type = "multinomial",
			seed = NA
		))
	)
})

# No att_true pin: NULL seed draws from the ambient stream.
test_that("getTes() runs on a NULL-seed coefs object and preserves the RNG", {
	coefs_null <- coefs_nm
	coefs_null$seed <- NULL

	expect_no_error(getTes(coefs_null))

	set.seed(3)
	before <- .Random.seed
	invisible(getTes(coefs_null))
	expect_identical(.Random.seed, before)
})

test_that("genCoefs(seed = NA) runs silently and honors an outer set.seed()", {
	expect_no_error(
		genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = NA)
	)

	set.seed(99)
	a <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = NA)
	set.seed(99)
	b <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = NA)
	expect_identical(a$beta, b$beta)
	expect_identical(a$theta, b$theta)
})

test_that("genCoefsCore(seed = NA) runs silently and honors an outer set.seed()", {
	expect_no_error(
		genCoefsCore(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			seed = NA
		)
	)

	set.seed(123)
	a <- genCoefsCore(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = NA
	)
	set.seed(123)
	b <- genCoefsCore(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = NA
	)
	expect_identical(a$beta, b$beta)
	expect_identical(a$theta, b$theta)
})

test_that("simulateDataCore(seed = NA) runs silently and honors an outer set.seed()", {
	beta <- genCoefsCore(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)$beta

	expect_no_error(
		simulateDataCore(
			N = 30,
			T = 5,
			G = 3,
			d = 2,
			sig_eps_sq = 1,
			sig_eps_c_sq = 1,
			beta = beta,
			seed = NA
		)
	)

	set.seed(55)
	a <- simulateDataCore(
		N = 30,
		T = 5,
		G = 3,
		d = 2,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		beta = beta,
		seed = NA
	)
	set.seed(55)
	b <- simulateDataCore(
		N = 30,
		T = 5,
		G = 3,
		d = 2,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		beta = beta,
		seed = NA
	)
	expect_equal(a$y, b$y)
	expect_identical(a$X, b$X)
})

test_that("the data-gen functions reject invalid seeds with the canonical message", {
	expect_error(
		genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = "x"),
		regexp = "seed must be"
	)
	expect_error(
		genCoefs(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			seed = c(1, 2)
		),
		regexp = "seed must be"
	)
	expect_error(
		genCoefsCore(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			seed = "x"
		),
		regexp = "seed must be"
	)
	expect_error(
		genCoefsCore(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			seed = c(1, 2)
		),
		regexp = "seed must be"
	)

	beta <- genCoefsCore(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)$beta
	expect_error(
		simulateDataCore(
			N = 30,
			T = 5,
			G = 3,
			d = 2,
			sig_eps_sq = 1,
			sig_eps_c_sq = 1,
			beta = beta,
			seed = "x"
		),
		regexp = "seed must be"
	)
	expect_error(
		simulateDataCore(
			N = 30,
			T = 5,
			G = 3,
			d = 2,
			sig_eps_sq = 1,
			sig_eps_c_sq = 1,
			beta = beta,
			seed = c(1, 2)
		),
		regexp = "seed must be"
	)
})
