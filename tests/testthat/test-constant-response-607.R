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

test_that("a response that is constant in the rows used is rejected (#607)", {
	# The first four units are treated in every period and dropped.
	always <- pd$unit %in% unique(pd$unit)[1:4]
	pd$treatment[always] <- 1L
	pd$y[always] <- seq_len(sum(always))
	for (f in list(fetwfe, etwfe, betwfe, twfeCovs)) {
		expect_error(
			suppressWarnings(f(
				pdata = pd,
				time_var = "time",
				unit_var = "unit",
				treatment = "treatment",
				response = "y",
				covs = "cov1"
			)),
			"response column 'y' is constant in the rows used"
		)
	}
})

test_that("a response that varies only by period is rejected (#607)", {
	df <- expand.grid(time = 1:4, id = 1:64)
	first_treated <- c(2, 3, 4, Inf)[(df$id - 1) %/% 16 + 1]
	df$unit <- sprintf("u%02d", df$id)
	df$treatment <- as.integer(df$time >= first_treated)
	df$y <- as.numeric(df$time == 3)
	for (f in list(fetwfe, etwfe, betwfe, twfeCovs)) {
		expect_error(
			f(
				pdata = df,
				time_var = "time",
				unit_var = "unit",
				treatment = "treatment",
				response = "y"
			),
			"estimated noise variance `sig_eps_sq` is 0"
		)
	}
})
