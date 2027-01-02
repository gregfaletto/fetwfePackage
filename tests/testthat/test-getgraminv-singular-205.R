# getGramInv() graceful degradation on near-singular and exactly-singular
# Grams: warns "not invertible" and returns list(gram_inv = NA, calc_ses = FALSE).
# Columns in very different units are not singular.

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
	N <- 20L
	T <- 2L
	# The first two of 30 columns differ by less than the eigenvalue check
	# tolerates, but by enough for the rank check and for solve().
	X_final <- .make_X_for_eigvals(N, T, rep(1, 30))
	X_final[, 2] <- X_final[, 1] + 1.3e-7 * X_final[, 2]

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

test_that("getGramInv() inverts orthogonal columns in very different units (#713)", {
	eigvals <- c(1, 1, 1.5e-16)
	X_final <- .make_X_for_eigvals(60L, 2L, eigvals)
	for (j in c(1L, 3L)) {
		expect_no_warning(
			res <- getGramInv(
				N = 60L,
				T = 2L,
				X_final = X_final,
				treat_inds = j,
				num_treats = 1L,
				calc_ses = TRUE
			)
		)
		expect_true(res$calc_ses)
		expect_equal(
			as.numeric(res$gram_inv),
			1 / eigvals[j],
			tolerance = 1e-8
		)
	}
})

test_that("getGramInv() rejects singular designs in large panels (#713)", {
	set.seed(713)
	accepted <- replicate(50, {
		X_final <- matrix(rnorm(2400 * 3), 2400, 3)
		X_final[, 2] <- X_final[, 1] + 1e-9 * X_final[, 2]
		suppressWarnings(getGramInv(
			N = 600L,
			T = 4L,
			X_final = X_final,
			treat_inds = 1:3,
			num_treats = 3L,
			calc_ses = TRUE
		))$calc_ses
	})
	expect_false(any(accepted))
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
