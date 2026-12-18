library(testthat)
library(fetwfe)

# .riesz_feasible() defaults rtol to 1e-6 (above CD round-off ~1e-9..1e-8),
# separate from the convergence tolerance riesz_tol.
test_that(".riesz_feasible() accepts round-off but rejects genuine infeasibility (#351)", {
	ln <- 0.19

	expect_true(fetwfe:::.riesz_feasible(ln, ln))
	expect_true(fetwfe:::.riesz_feasible(ln * (1 + 1e-9), ln))
	expect_true(fetwfe:::.riesz_feasible(ln * (1 + 1e-8), ln))
	expect_true(fetwfe:::.riesz_feasible(ln * (1 + 1e-7), ln))

	expect_false(fetwfe:::.riesz_feasible(ln * (1 + 1e-3), ln))
	expect_false(fetwfe:::.riesz_feasible(ln * 17, ln))

	expect_identical(
		fetwfe:::.riesz_feasible(
			c(ln * (1 + 1e-8), ln * (1 + 1e-3)),
			c(ln, ln)
		),
		c(TRUE, FALSE)
	)

	expect_false(fetwfe:::.riesz_feasible(ln * (1 + 1e-8), ln, rtol = 1e-9))
	expect_true(fetwfe:::.riesz_feasible(ln * (1 + 1e-8), ln, rtol = 1e-6))
})
