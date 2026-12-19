# getGramInv() graceful degradation on near-singular and exactly-singular
# Grams: warns "not invertible" and returns list(gram_inv = NA, calc_ses = FALSE).

# Centered orthonormal basis scaled so (1/n) X'X has target eigenvalues.
.make_X_for_eigvals <- function(N, T, eigvals) {
	n <- N * T
	p <- length(eigvals)
	set.seed(205)
	M <- scale(matrix(stats::rnorm(n * p), n, p), center = TRUE, scale = FALSE)
	Q <- qr.Q(qr(M))[, seq_len(p), drop = FALSE] # orthonormal, centered basis
	Q %*% diag(sqrt(n * eigvals), p, p)
}

test_that("getGramInv() does not abort on a near-singular Gram (#205)", {
	N <- 60L
	T <- 2L
	# Smallest eigenvalue sits above the old 1e-16 floor (so the old guard missed
	# it) and below .Machine$double.eps (solve()'s tolerance).
	X_final <- .make_X_for_eigvals(N, T, c(1, 1, 1.5e-16))

	expect_warning(
		res <- getGramInv(
			N = N,
			T = T,
			X_final = X_final,
			treat_inds = 1L,
			num_treats = 1L,
			calc_ses = TRUE
		),
		"not invertible"
	)
	expect_false(res$calc_ses)
	expect_true(length(res$gram_inv) == 1L && is.na(res$gram_inv))
})

test_that("getGramInv() degrades gracefully on an exactly-singular Gram (#205)", {
	N <- 20L
	T <- 2L
	set.seed(205)
	z1 <- stats::rnorm(N * T)
	z2 <- stats::rnorm(N * T)
	X_final <- cbind(z1, z1, z2) # duplicated column -> exactly rank-deficient

	expect_warning(
		res <- getGramInv(
			N = N,
			T = T,
			X_final = X_final,
			treat_inds = 1L,
			num_treats = 1L,
			calc_ses = TRUE
		),
		"not invertible"
	)
	expect_false(res$calc_ses)
	expect_true(length(res$gram_inv) == 1L && is.na(res$gram_inv))
})
