# #610: with calc_ses = FALSE, catt_ses must be named by cohort and the
# missing standard errors must be double NA, not logical NA.

test_that("calc_ses = FALSE fits return named catt_ses and double NA SEs (#610)", {
	sim <- simulateData(
		genCoefs(G = 2, T = 4, d = 2, density = 0.5, eff_size = 2, seed = 1),
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 2
	)
	se_fields <- c("att_se", "catt_ses")

	fits <- list(
		fetwfe = fetwfeWithSimulatedData(sim, q = 1),
		betwfe = betwfeWithSimulatedData(sim, q = 1),
		# A large penalty selects every treatment effect out.
		fetwfe_selected_out = fetwfeWithSimulatedData(
			sim,
			gls = FALSE,
			lambda_selection = "bic",
			lambda.min = 999,
			lambda.max = 1000
		),
		betwfe_selected_out = betwfeWithSimulatedData(
			sim,
			q = 1,
			lambda_selection = "bic",
			lambda.min = 999,
			lambda.max = 1000
		)
	)

	for (nm in names(fits)) {
		fit <- fits[[nm]]
		expect_false(fit$internal$calc_ses, info = nm)
		expect_identical(names(fit$catt_hats), c("2", "3"), info = nm)
		expect_identical(names(fit$catt_ses), c("2", "3"), info = nm)
		for (field in se_fields) {
			expect_true(is.double(fit[[field]]), info = paste(nm, field))
			expect_true(all(is.na(fit[[field]])), info = paste(nm, field))
		}
	}
	expect_true(all(fits$fetwfe_selected_out$catt_hats == 0))
	expect_true(all(fits$betwfe_selected_out$catt_hats == 0))
})
