# simultaneousCIs() inherits fit$alpha when alpha is omitted (matching catt_df
# simultaneous bounds) and still honors an explicit alpha override.

make_alpha_panel <- function(seed = 101, G = 4, T = 6, d = 2, N = 200) {
	coefs <- genCoefs(
		G = G,
		T = T,
		d = d,
		density = 0.5,
		eff_size = 2,
		seed = seed
	)
	simulateData(coefs, N = N, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = seed)
}

test_that("simultaneousCIs() inherits the fit's alpha when not supplied (#324)", {
	sim <- make_alpha_panel()

	check_inherits <- function(fit, label) {
		expect_equal(fit$alpha, 0.10, info = label)

		sci <- simultaneousCIs(fit, family = "cohort") # method = "analytic" default
		expect_equal(sci$alpha, 0.10, info = label)

		expect_equal(
			sci$ci$simultaneous_ci_low,
			fit$catt_df$ci_low,
			info = label
		)
		expect_equal(
			sci$ci$simultaneous_ci_high,
			fit$catt_df$ci_high,
			info = label
		)

		sci_explicit <- simultaneousCIs(fit, family = "cohort", alpha = 0.10)
		expect_equal(
			sci$ci$simultaneous_ci_low,
			sci_explicit$ci$simultaneous_ci_low,
			info = label
		)

		sci05 <- simultaneousCIs(fit, family = "cohort", alpha = 0.05)
		expect_equal(sci05$alpha, 0.05, info = label)
		fin <- is.finite(fit$catt_df$se) & fit$catt_df$se > 0
		skip_if_not(sum(fin) >= 1L)
		w10 <- (sci$ci$simultaneous_ci_high - sci$ci$simultaneous_ci_low)[fin]
		w05 <- (sci05$ci$simultaneous_ci_high - sci05$ci$simultaneous_ci_low)[
			fin
		]
		expect_true(all(w10 < w05), info = label)
	}

	check_inherits(
		fetwfeWithSimulatedData(sim, alpha = 0.10, lambda_selection = "bic"),
		"fetwfe"
	)
	check_inherits(twfeCovsWithSimulatedData(sim, alpha = 0.10), "twfeCovs")
})
