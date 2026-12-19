library(testthat)
library(fetwfe)

# Model-size diagnostics count selected slopes only (excluding theta_hat[1]);
# the lambda_star_model_size equality is what discriminates from intercept+1.
test_that("reported model sizes count features and exclude the intercept (#269)", {
	skip_if_not_installed("lme4")

	cf <- genCoefs(G = 4, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 269)
	sim <- simulateData(
		cf,
		N = 160,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 269
	)
	base <- list(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		q = 0.5,
		verbose = FALSE
	)

	check_invariant <- function(res) {
		p <- res$p
		n_slopes <- sum(res$internal$theta_hat[2:(p + 1)] != 0)
		expect_identical(
			as.integer(res$lambda_star_model_size),
			as.integer(n_slopes)
		)
		expect_gte(res$lambda.max_model_size, 0L)
		expect_lte(res$lambda.max_model_size, res$lambda_star_model_size)
		expect_lte(res$lambda_star_model_size, res$lambda.min_model_size)
		expect_lte(res$lambda.min_model_size, p)
	}

	check_invariant(do.call(fetwfe, c(base, list(lambda_selection = "bic"))))
	check_invariant(do.call(fetwfe, c(base, list(lambda_selection = "cv"))))
})
