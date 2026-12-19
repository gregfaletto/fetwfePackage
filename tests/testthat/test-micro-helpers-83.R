library(testthat)
library(fetwfe)

# Unit tests for .cohort_block_inds() and .multinomial_cov() in R/utility.R.

test_that(".cohort_block_inds returns the correct range for an interior cohort", {
	expect_equal(
		fetwfe:::.cohort_block_inds(
			g = 2L,
			G = 4L,
			first_inds = c(1L, 4L, 6L, 9L),
			num_treats = 10L
		),
		4L:5L
	)
})

test_that(".cohort_block_inds returns the correct range for the last cohort", {
	expect_equal(
		fetwfe:::.cohort_block_inds(
			g = 4L,
			G = 4L,
			first_inds = c(1L, 4L, 6L, 9L),
			num_treats = 10L
		),
		9L:10L
	)
})

test_that(".cohort_block_inds returns the correct range for the singleton R = 1 case", {
	expect_equal(
		fetwfe:::.cohort_block_inds(
			g = 1L,
			G = 1L,
			first_inds = 1L,
			num_treats = 7L
		),
		1L:7L
	)
})

test_that(".cohort_block_inds matches the prior inline construction for all cohorts in a panel", {
	first_inds <- c(1L, 3L, 6L, 10L)
	R <- 4L
	num_treats <- 12L
	for (g in seq_len(R)) {
		first_ind_g <- first_inds[g]
		last_ind_g <- if (g < R) first_inds[g + 1] - 1L else num_treats
		expected <- first_ind_g:last_ind_g
		expect_identical(
			fetwfe:::.cohort_block_inds(g, R, first_inds, num_treats),
			expected
		)
	}
})

test_that(".multinomial_cov returns a symmetric matrix with the documented form", {
	probs <- c(0.3, 0.5)
	expected <- matrix(c(0.21, -0.15, -0.15, 0.25), 2L, 2L)
	res <- fetwfe:::.multinomial_cov(probs)
	expect_equal(res, expected, tolerance = 1e-14)
	expect_equal(t(res), res, tolerance = 1e-14)
})

test_that(".multinomial_cov diagonal is probs * (1 - probs); off-diagonal is -outer", {
	probs <- c(0.1, 0.2, 0.4)
	res <- fetwfe:::.multinomial_cov(probs)
	expect_equal(diag(res), probs * (1 - probs), tolerance = 1e-14)
	expect_equal(res[1L, 2L], -0.1 * 0.2, tolerance = 1e-14)
	expect_equal(res[1L, 3L], -0.1 * 0.4, tolerance = 1e-14)
	expect_equal(res[2L, 3L], -0.2 * 0.4, tolerance = 1e-14)
	expect_equal(t(res), res, tolerance = 1e-14)
	expect_equal(dim(res), c(3L, 3L))
})

test_that(".multinomial_cov matches the prior inline -outer/diag construction", {
	probs <- c(0.2, 0.3, 0.1)
	S_ref <- -outer(probs, probs)
	diag(S_ref) <- probs * (1 - probs)
	expect_equal(
		fetwfe:::.multinomial_cov(probs),
		S_ref,
		tolerance = 1e-14
	)
})

test_that(".multinomial_cov works for length-1 probs (degenerate single-cohort case)", {
	probs <- 0.4
	res <- fetwfe:::.multinomial_cov(probs)
	expect_equal(dim(res), c(1L, 1L))
	expect_equal(res[1L, 1L], 0.24, tolerance = 1e-14)
})
