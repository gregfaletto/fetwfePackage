# Converter/validator input diagnostics: attgtToFetwfeDf() row-order
# invariance and Inf never-treated coding; named NA errors in estimator inputs.

.attgt_397 <- local({
	set.seed(397)
	data.frame(
		unit = rep(1:6, each = 4),
		period = rep(1:4, times = 6),
		G = rep(c(0, 0, 2, 2, 3, 3), each = 4),
		Y = stats::rnorm(24),
		x1 = rep(stats::rnorm(6), each = 4)
	)
})
.conv_397 <- function(d) {
	attgtToFetwfeDf(
		d,
		yname = "Y",
		tname = "period",
		idname = "unit",
		gname = "G",
		covars = "x1"
	)
}

test_that("attgtToFetwfeDf: no false 'reversal' warning; output is row-order-invariant; Inf accepted (#397)", {
	asc <- .conv_397(.attgt_397[order(.attgt_397$period), ])

	# Descending time must not warn; internal sorting makes output order-invariant.
	w <- testthat::capture_warnings(
		desc <- .conv_397(.attgt_397[order(-.attgt_397$period), ])
	)
	expect_false(any(grepl("switch from treated back", w)))
	expect_identical(asc, desc)

	attgt_inf <- .attgt_397
	attgt_inf$G[attgt_inf$G == 0] <- Inf
	expect_identical(.conv_397(.attgt_397), .conv_397(attgt_inf))
})

test_that("the estimator input validator names NA response / time / indep_counts violations (#397)", {
	skip_if_not_installed("lme4")
	cf <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 1)
	sim <- simulateData(
		cf,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	base <- list(
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		verbose = FALSE
	)

	pd_resp <- sim$pdata
	pd_resp[[sim$response]][1] <- NA
	expect_error(
		do.call(etwfe, c(list(pdata = pd_resp), base)),
		"response column.*must not contain missing"
	)

	pd_time <- sim$pdata
	pd_time[[sim$time_var]][1] <- NA_integer_
	expect_error(
		do.call(etwfe, c(list(pdata = pd_time), base)),
		"time_var column.*must not contain missing"
	)

	expect_error(
		do.call(
			etwfe,
			c(list(pdata = sim$pdata, indep_counts = c(18L, NA, 6L)), base)
		),
		"indep_counts must not contain missing"
	)

	expect_s3_class(
		do.call(etwfe, c(list(pdata = sim$pdata), base)),
		"fetwfe_etwfe"
	)
})
