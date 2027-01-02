# getGramInv() graceful degradation on near-singular and exactly-singular
# Grams: warns "not invertible" and returns list(gram_inv = NA, calc_ses = FALSE).
# Columns in very different units are not singular. The clustered variance and the
# bootstrap scores reject singular designs too.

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

test_that("getGramInv() rejects redundant dummies in millions of rows (#713)", {
	skip_on_cran()
	# Four groups, one dummy for each. Equal values make the rounding error of
	# the Gram matrix grow with the number of rows.
	units <- c(36424, 1518, 561514, 544)
	X_final <- outer(rep.int(1:4, 5 * units), 1:4, "==") + 0

	expect_warning(
		res <- getGramInv(600000L, 5L, X_final, 1:4, 4L, calc_ses = TRUE),
		"not invertible"
	)
	expect_false(res$calc_ses)
})

test_that("all three checks reject a nearly redundant column (#713)", {
	N <- 30L
	T <- 4L
	set.seed(713)
	X <- matrix(rnorm(N * T * 3L), N * T, 3L)
	y <- rnorm(N * T)
	# lm.fit() drops this column, but solve() can invert the Gram matrix.
	X[, 2L] <- X[, 1L] + 8e-8 * X[, 2L]

	expect_warning(
		res <- getGramInv(N, T, X, 3L, 1L, calc_ses = TRUE),
		"not invertible"
	)
	expect_false(res$calc_ses)
	# Fewer effects than columns, because the check must count the columns.
	expect_error(
		.build_regression_if(X, y, N, T, diag(3L)[, 3L, drop = FALSE]),
		"not invertible"
	)
	expect_error(
		.assemble_cluster_robust_sandwich(X, y, N, T, treat_inds = 3L),
		"not invertible"
	)
	expect_warning(
		res <- .assemble_cluster_robust_sandwich(
			X,
			y,
			N,
			T,
			treat_inds = 3L,
			on_singular = "degrade"
		),
		"not invertible"
	)
	expect_null(res$sandwich_full)
})

test_that("a column that is constant up to rounding is singular (#713)", {
	N <- 30L
	T <- 4L
	set.seed(713)
	X <- matrix(rnorm(N * T * 3L), N * T, 3L)
	y <- rnorm(N * T)
	X[, 2L] <- 1e10 * c(0.1 + 0.2, rep(0.3, N * T - 1L))

	expect_warning(
		res <- getGramInv(N, T, X, 3L, 1L, calc_ses = TRUE),
		"not invertible"
	)
	expect_false(res$calc_ses)
	expect_error(
		.compute_cluster_robust_sandwich(X, y, N, T),
		"not invertible"
	)
	expect_error(
		.build_regression_if(X, y, N, T, diag(3L)),
		"not invertible"
	)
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
