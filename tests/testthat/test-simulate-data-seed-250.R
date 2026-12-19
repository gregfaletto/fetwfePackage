library(testthat)
library(fetwfe)

# simulateData() seed contract: NULL (ambient + warning), NA (silent ambient),
# single numeric (silent reproducible), and invalid-seed rejection.
# The bare simulateData() calls below are the only live unseeded calls in tests.

.seed250_coefs <- function() {
	genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 123)
}
.SEED250_N <- 60L

test_that("simulateData default draws from the ambient RNG and warns (#250)", {
	coefs <- .seed250_coefs()

	expect_warning(
		simulateData(
			coefs,
			N = .SEED250_N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5
		),
		"ambient"
	)

	a <- suppressWarnings(simulateData(
		coefs,
		N = .SEED250_N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5
	))
	b <- suppressWarnings(simulateData(
		coefs,
		N = .SEED250_N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5
	))
	expect_false(identical(a$y, b$y))
})

test_that("simulateData seed = NA is silent and respects the ambient RNG (#250)", {
	coefs <- .seed250_coefs()

	expect_warning(
		simulateData(
			coefs,
			N = .SEED250_N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = NA
		),
		NA
	)

	set.seed(20250250L)
	a <- simulateData(
		coefs,
		N = .SEED250_N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	set.seed(20250250L)
	b <- simulateData(
		coefs,
		N = .SEED250_N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	expect_equal(a$y, b$y)

	set.seed(99999L)
	c <- simulateData(
		coefs,
		N = .SEED250_N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	expect_false(identical(a$y, c$y))
})

test_that("simulateData seed = <int> is silent and reproducible (#250)", {
	coefs <- .seed250_coefs()

	expect_warning(
		simulateData(
			coefs,
			N = .SEED250_N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 456
		),
		NA
	)

	set.seed(1L)
	a <- simulateData(
		coefs,
		N = .SEED250_N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 456
	)
	set.seed(2L)
	b <- simulateData(
		coefs,
		N = .SEED250_N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 456
	)
	expect_equal(a$y, b$y)
	expect_identical(a$X, b$X)
	expect_identical(a$assignments, b$assignments)

	d <- simulateData(
		coefs,
		N = .SEED250_N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 789
	)
	expect_false(identical(a$y, d$y))
})

test_that("simulateData rejects invalid seed values (#250)", {
	coefs <- .seed250_coefs()

	expect_error(
		simulateData(
			coefs,
			N = .SEED250_N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = "x"
		),
		"seed must be"
	)
	expect_error(
		simulateData(
			coefs,
			N = .SEED250_N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = c(1, 2)
		),
		"seed must be"
	)
})
