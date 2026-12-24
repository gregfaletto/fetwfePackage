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

fit <- function(f, data = pd, covs = "cov1", ...) {
	f(
		pdata = data,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = covs,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		...
	)
}

test_that("covs may not reuse a role column or repeat a name (#601)", {
	for (f in list(fetwfe, etwfe, betwfe, twfeCovs)) {
		for (col in c("y", "treatment", "time", "unit")) {
			expect_error(
				fit(f, covs = c("cov1", col)),
				paste0("unit_var column; got: ", col)
			)
		}
		expect_error(fit(f, covs = c("cov1", "cov1")), "repeated: cov1")
	}
})
