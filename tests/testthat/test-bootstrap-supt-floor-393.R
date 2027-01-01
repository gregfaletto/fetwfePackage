# Pointwise Gaussian floors on simultaneousCIs(method = "bootstrap"):
# sup-t crit >= qnorm(1 - alpha / 2) and adjusted p >= pointwise two-sided p.

test_that(".simultaneous_bootstrap_crit() floors the K>=2 sup-t crit at qnorm(1-alpha/2) (#393)", {
	alpha <- 0.05
	z <- stats::qnorm(1 - alpha / 2)
	N <- 200L
	# Near-identical IF columns make the raw sup-t MC quantile dip below z.
	set.seed(393)
	v <- stats::rnorm(N)
	F_mat <- sapply(1:3, function(k) v + 0.01 * stats::rnorm(N))
	# Loop seeds so at least one dips on any platform.
	crits <- vapply(
		1:8,
		function(s) {
			fetwfe:::.simultaneous_bootstrap_crit(
				F_mat,
				n = N,
				alpha = alpha,
				B = 1000,
				var_ref = 1 / N,
				w2 = rep(1, 3),
				multiplier = "rademacher",
				seed = s
			)$crit
		},
		numeric(1)
	)
	expect_true(all(crits >= z))
})

test_that("simultaneousCIs(method='bootstrap') is never anti-conservative vs pointwise (#393)", {
	# Real fit where unfloored adjusted p dips below pointwise; crit tested above.
	coefs <- genCoefs(
		G = 2,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 27
	)
	sim <- simulateData(
		coefs,
		N = 200,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 27
	)
	fit <- fetwfeWithSimulatedData(sim)
	alpha <- fit$alpha
	for (bs in 1:8) {
		sc <- suppressWarnings(simultaneousCIs(
			fit,
			family = "cohort",
			method = "bootstrap",
			B = 1000,
			seed = bs
		))
		est <- sc$ci$estimate
		se <- (sc$ci$simultaneous_ci_high - est) / sc$critical_value
		pw_p <- 2 * stats::pnorm(-abs(est / se))
		expect_gte(sc$critical_value, sc$pointwise_critical_value)
		expect_true(all(
			sc$ci$simultaneous_ci_low <= sc$ci$pointwise_ci_low + 1e-10
		))
		expect_true(all(
			sc$ci$simultaneous_ci_high >= sc$ci$pointwise_ci_high - 1e-10
		))
		ok <- is.na(sc$adjusted_p_values) |
			(sc$adjusted_p_values >= pw_p - 1e-10)
		expect_true(all(ok))
	}
})
