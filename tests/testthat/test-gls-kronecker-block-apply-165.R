# Block-apply GLS whitening in .estimate_variance_and_gls() vs. explicit
# Kronecker reference, including the sig_eps_c_sq = 0 diagonal edge case.

library(testthat)

test_that("block-apply identity `(I_N kron A) %*% vec(M) = vec(A %*% M)` holds (sanity prologue)", {
	set.seed(1L)
	N <- 7L
	T <- 4L
	p <- 3L
	A <- matrix(rnorm(T * T), nrow = T, ncol = T)
	y <- rnorm(N * T)
	X <- matrix(rnorm(N * T * p), nrow = N * T, ncol = p)

	y_kron <- as.vector(kronecker(diag(N), A) %*% y)
	X_kron <- kronecker(diag(N), A) %*% X

	y_block <- as.vector(A %*% matrix(y, nrow = T))
	X_block <- matrix(A %*% matrix(X, nrow = T), nrow = N * T, ncol = p)

	expect_equal(y_block, y_kron, tolerance = 1e-10)
	expect_equal(
		X_block,
		matrix(X_kron, nrow = N * T, ncol = p),
		tolerance = 1e-10
	)
})

test_that(".estimate_variance_and_gls() matches explicit Kronecker GLS form (load-bearing)", {
	# Supply variances so REML does not run; this tests the GLS transform only.
	set.seed(42L)
	N <- 12L
	T <- 5L
	p <- 7L
	y <- rnorm(N * T)
	X_mod <- matrix(rnorm(N * T * p), nrow = N * T, ncol = p)
	X_ints <- X_mod
	sig_eps_sq <- 2.3
	sig_eps_c_sq <- 1.1

	res <- fetwfe:::.estimate_variance_and_gls(
		y = y,
		X_ints = X_ints,
		X_mod = X_mod,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		N = N,
		T = T,
		p = p,
		verbose = FALSE
	)

	J_over_T <- matrix(1 / T, nrow = T, ncol = T)
	Omega_sqrt_inv <- (1 / sqrt(sig_eps_sq)) *
		(diag(T) - J_over_T) +
		(1 / sqrt(sig_eps_sq + T * sig_eps_c_sq)) * J_over_T
	A <- sqrt(sig_eps_sq) * Omega_sqrt_inv
	big_kron <- kronecker(diag(N), A)
	y_gls_ref <- big_kron %*% y # (N*T) x 1 matrix
	X_gls_ref <- big_kron %*% X_mod # (N*T) x p matrix

	expect_equal(
		res$y_gls,
		y_gls_ref,
		tolerance = 1e-10,
		ignore_attr = "dimnames"
	)
	expect_equal(
		res$X_gls,
		X_gls_ref,
		tolerance = 1e-10,
		ignore_attr = "dimnames"
	)
	expect_identical(res$sig_eps_sq, sig_eps_sq)
	expect_identical(res$sig_eps_c_sq, sig_eps_c_sq)
})

test_that(".estimate_variance_and_gls() handles sig_eps_c_sq = 0 (edge case)", {
	set.seed(7L)
	N <- 30L
	T <- 4L
	p <- 5L
	y <- rnorm(N * T)
	X_mod <- matrix(rnorm(N * T * p), nrow = N * T, ncol = p)
	X_ints <- X_mod
	sig_eps_sq <- 1.5
	sig_eps_c_sq <- 0

	res <- fetwfe:::.estimate_variance_and_gls(
		y = y,
		X_ints = X_ints,
		X_mod = X_mod,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		N = N,
		T = T,
		p = p,
		verbose = FALSE
	)

	J_over_T <- matrix(1 / T, nrow = T, ncol = T)
	Omega_sqrt_inv <- (1 / sqrt(sig_eps_sq)) *
		(diag(T) - J_over_T) +
		(1 / sqrt(sig_eps_sq + T * sig_eps_c_sq)) * J_over_T
	A <- sqrt(sig_eps_sq) * Omega_sqrt_inv
	big_kron <- kronecker(diag(N), A)

	# tolerance = 0 is deliberate: at sig_eps_c_sq = 0, A is exact diagonal
	# (off-diagonals cancel identically), so both operation orders are bit-equal.
	expect_equal(
		res$y_gls,
		big_kron %*% y,
		tolerance = 0,
		ignore_attr = "dimnames"
	)
	expect_equal(
		res$X_gls,
		big_kron %*% X_mod,
		tolerance = 0,
		ignore_attr = "dimnames"
	)
})
