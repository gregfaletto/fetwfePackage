# Vectorized my_scale(): zero-mean/unit-sd output, base::scale attributes,
# zero-variance guard (scale = 1), and parity with sweep-based reference.

library(testthat)

test_that("my_scale centers columns to mean 0 and scales to unit sd", {
	set.seed(1L)
	x <- matrix(rnorm(200L * 7L), nrow = 200L, ncol = 7L)
	out <- fetwfe:::my_scale(x)
	expect_equal(unname(colMeans(out)), rep(0, 7L), tolerance = 1e-12)
	expect_equal(
		unname(apply(out, 2L, sd)),
		rep(1, 7L),
		tolerance = 1e-12
	)
})

test_that("my_scale's attributes match base::scale's contract", {
	set.seed(2L)
	x <- matrix(rnorm(50L * 4L), nrow = 50L, ncol = 4L)
	out <- fetwfe:::my_scale(x)
	expect_equal(
		attr(out, "scaled:center"),
		colMeans(x),
		tolerance = 1e-12
	)
	expect_equal(
		unname(attr(out, "scaled:scale")),
		unname(apply(x, 2L, sd)),
		tolerance = 1e-12
	)
})

test_that("my_scale handles zero-variance columns by setting scale to 1", {
	set.seed(3L)
	x <- matrix(rnorm(80L * 5L), nrow = 80L, ncol = 5L)
	x[, 3L] <- 3.5 # constant
	out <- fetwfe:::my_scale(x)
	expect_equal(attr(out, "scaled:center")[3L], 3.5, tolerance = 1e-12)
	expect_equal(attr(out, "scaled:scale")[3L], 1, tolerance = 1e-12)
	expect_true(all(out[, 3L] == 0))
	expect_equal(
		unname(colMeans(out[, -3L])),
		rep(0, 4L),
		tolerance = 1e-12
	)
	expect_equal(
		unname(apply(out[, -3L], 2L, sd)),
		rep(1, 4L),
		tolerance = 1e-12
	)
})

test_that("my_scale parity against a hand-coded reference on full-rank inputs", {
	old_my_scale <- function(x) {
		ctr <- colMeans(x)
		sds <- apply(x, 2L, sd)
		zero_sd <- (sds == 0)
		ctr2 <- ctr
		sds2 <- sds
		sds2[zero_sd] <- 1
		scaled <- sweep(x, 2L, ctr2, FUN = "-")
		scaled <- sweep(scaled, 2L, sds2, FUN = "/")
		attr(scaled, "scaled:center") <- ctr2
		attr(scaled, "scaled:scale") <- sds2
		scaled
	}
	set.seed(4L)
	x <- matrix(rnorm(400L * 12L), nrow = 400L, ncol = 12L)
	old_out <- old_my_scale(x)
	new_out <- fetwfe:::my_scale(x)
	expect_equal(
		as.vector(new_out),
		as.vector(old_out),
		tolerance = 1e-12
	)
	expect_equal(
		attr(new_out, "scaled:center"),
		attr(old_out, "scaled:center"),
		tolerance = 1e-12
	)
	expect_equal(
		attr(new_out, "scaled:scale"),
		attr(old_out, "scaled:scale"),
		tolerance = 1e-12
	)
})
