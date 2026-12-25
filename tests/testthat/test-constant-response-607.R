coefs <- genCoefs(
	G = 3,
	T = 5,
	d = 1,
	density = 0.5,
	eff_size = 1,
	seed = 600
)
pd <- simulateData(
	coefs,
	N = 90,
	sig_eps_sq = 0.5,
	sig_eps_c_sq = 0.5,
	seed = 600
)$pdata
pd$y <- 5

test_that("a constant response is rejected by name (#607)", {
	# Estimated and supplied variances reach different failures without the check.
	for (sig in list(c(NA, NA), c(0.5, 0.5))) {
		for (f in list(fetwfe, etwfe, betwfe, twfeCovs)) {
			expect_error(
				f(
					pdata = pd,
					time_var = "time",
					unit_var = "unit",
					treatment = "treatment",
					response = "y",
					covs = "cov1",
					sig_eps_sq = sig[1],
					sig_eps_c_sq = sig[2]
				),
				"response column 'y' must not be constant"
			)
		}
	}
})
