# getTes() distribution argument integrates propensity-weighted truth over
# gaussian vs uniform covariates (marginal assignment is unaffected).

.cf_cov <- genCoefs(
	G = 3,
	T = 5,
	d = 2,
	density = 0.5,
	eff_size = 2,
	assignment_type = "multinomial",
	assignment_strength = 2,
	seed = 11
)
.cf_marg <- genCoefs(
	G = 3,
	T = 5,
	d = 2,
	density = 0.5,
	eff_size = 2,
	seed = 11
)

test_that("getTes() `distribution` arg contract: default back-compat, effect, marginal no-op, validation (#398)", {
	expect_equal(getTes(.cf_cov), getTes(.cf_cov, "gaussian"))

	g <- getTes(.cf_cov, "gaussian")
	u <- getTes(.cf_cov, "uniform")
	expect_false(isTRUE(all.equal(u$cohort_weights, g$cohort_weights)))
	expect_false(isTRUE(all.equal(u$att_true, g$att_true)))

	expect_equal(getTes(.cf_marg, "uniform"), getTes(.cf_marg, "gaussian"))

	expect_error(getTes(.cf_cov, "poisson"))
})

test_that("getTes(distribution = 'uniform') matches the uniform-X sampling it claims to describe (#398)", {
	sim <- simulateData(
		.cf_cov,
		N = 30000,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		distribution = "uniform",
		seed = 7
	)
	# sim$assignments is never-treated-first, so [-1] is tie-proof treated counts.
	expect_identical(sim$assignments[1], sim$N_UNTREATED)
	emp_treated <- sim$assignments[-1] / sum(sim$assignments[-1])

	wu <- getTes(.cf_cov, "uniform")$cohort_weights
	wg <- getTes(.cf_cov, "gaussian")$cohort_weights
	l1_u <- sum(abs(emp_treated - wu))
	l1_g <- sum(abs(emp_treated - wg))

	expect_lt(l1_u, l1_g)
	expect_lt(l1_u, 0.02)
})
