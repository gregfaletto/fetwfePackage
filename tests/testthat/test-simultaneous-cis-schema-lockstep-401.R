library(testthat)
library(fetwfe)

# Lockstep checks: simultaneousCIs.<class> methods alias one implementation,
# and analytic/bootstrap simultaneous_cis objects share the same core schema.

test_that("simultaneousCIs.<class> methods are aliases of one implementation (#401 item 3)", {
	fe <- getS3method("simultaneousCIs", "fetwfe")
	expect_identical(getS3method("simultaneousCIs", "fetwfe_etwfe"), fe)
	expect_identical(getS3method("simultaneousCIs", "betwfe"), fe)
	expect_identical(getS3method("simultaneousCIs", "twfeCovs"), fe)
})

test_that("analytic and bootstrap simultaneous_cis share the same core schema (#401 item 6)", {
	core <- c(
		"ci",
		"adjusted_p_values",
		"critical_value",
		"pointwise_critical_value",
		"bonferroni_critical_value",
		"family",
		"alpha",
		"K"
	)
	cf <- genCoefs(G = 4, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 270)
	sim <- simulateData(
		cf,
		N = 160,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 270
	)
	fit <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		lambda_selection = "bic",
		verbose = FALSE
	)
	an <- simultaneousCIs(fit, family = "cohort", method = "analytic")
	bo <- simultaneousCIs(
		fit,
		family = "cohort",
		method = "bootstrap",
		B = 100L,
		seed = 1L
	)
	expect_s3_class(an, "simultaneous_cis")
	expect_s3_class(bo, "simultaneous_cis")
	expect_identical(names(an), core)
	expect_identical(names(bo)[seq_along(core)], core)
	expect_true(all(
		c("method", "B", "seed", "multiplier", "regime") %in% names(bo)
	))
	expect_identical(names(an$ci), names(bo$ci))
})
