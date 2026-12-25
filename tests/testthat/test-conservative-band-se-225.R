library(testthat)
library(fetwfe)

# Pin .cauchy_schwarz_se() directly and verify the conservative event-study
# band (where Sigma_2 > 0) and custom-contrast dispatch.

# G = 4, T = 6 gives cohort-pooling event times with strictly positive Sigma_2.
.cs_sim_225 <- local({
	sc <- genCoefs(G = 4, T = 6, d = 2, density = 0.5, eff_size = 1.5, seed = 7)
	simulateData(sc, N = 120, sig_eps_sq = 2, sig_eps_c_sq = 1, seed = 7)
})

.cs_fit_225 <- function(se_type) {
	fetwfe(
		pdata = .cs_sim_225$pdata,
		time_var = .cs_sim_225$time_var,
		unit_var = .cs_sim_225$unit_var,
		treatment = .cs_sim_225$treatment,
		covs = .cs_sim_225$covs,
		response = .cs_sim_225$response,
		sig_eps_sq = .cs_sim_225$sig_eps_sq,
		sig_eps_c_sq = .cs_sim_225$sig_eps_c_sq,
		q = 0.5,
		se_type = se_type,
		lambda_selection = "bic",
		verbose = FALSE
	)
}

.cs_fits_225 <- suppressMessages(list(
	default = .cs_fit_225("default"),
	conservative = .cs_fit_225("conservative"),
	cluster = .cs_fit_225("cluster")
))

.cs_se_from_band <- function(sci) {
	(sci$ci$pointwise_ci_high - sci$ci$estimate) / sci$pointwise_critical_value
}

test_that(".cauchy_schwarz_se is sqrt(v1)+sqrt(v2) and matches hand values (#225)", {
	v1 <- c(4, 0, 1, 9)
	v2 <- c(9, 5, 0, 16)
	got <- fetwfe:::.cauchy_schwarz_se(v1, v2)

	expect_equal(got, sqrt(v1) + sqrt(v2))
	expect_equal(got, c(5, sqrt(5), 1, 7))

	expect_equal(fetwfe:::.cauchy_schwarz_se(c(4, 0), c(0, 9)), c(2, 3))
	expect_equal(fetwfe:::.cauchy_schwarz_se(0, 0), 0)

	tight <- sqrt(v1 + v2)
	both <- v1 > 0 & v2 > 0
	expect_true(all(got[both] > tight[both]))
	expect_equal(got[!both], tight[!both])
})

test_that("conservative event-study band exceeds the tight band where v2>0 (#225)", {
	skip_if_not_installed("mvtnorm")
	sci_t <- simultaneousCIs(.cs_fits_225$default, family = "event_study")
	sci_c <- suppressMessages(
		simultaneousCIs(.cs_fits_225$conservative, family = "event_study")
	)

	expect_equal(sci_c$ci$estimate, sci_t$ci$estimate)

	se_t <- .cs_se_from_band(sci_t)
	se_c <- .cs_se_from_band(sci_c)
	fin <- is.finite(se_t) & is.finite(se_c) & se_t > 0
	expect_gte(sum(fin), 2L)

	expect_true(all(se_c[fin] >= se_t[fin] - 1e-9))
	expect_true(any(se_c[fin] > se_t[fin] + 1e-6))
})

test_that("simultaneousCIs(family='custom') is well-formed under cluster + conservative (#225)", {
	skip_if_not_installed("mvtnorm")
	for (st in c("cluster", "conservative")) {
		fit <- .cs_fits_225[[st]]
		nt <- length(fit$treat_inds)
		C <- rbind(rep(1 / nt, nt), c(1, rep(0, nt - 1)))

		sci <- suppressMessages(
			simultaneousCIs(fit, family = "custom", contrasts = C)
		)
		expect_identical(sci$K, 2L)
		expect_equal(
			sci$ci$estimate,
			as.numeric(C %*% fit$beta_hat[fit$treat_inds]),
			info = st
		)

		se <- .cs_se_from_band(sci)
		expect_true(all(is.finite(se) & se >= 0), info = st)

		pos <- se > 0
		w_sim <- (sci$ci$simultaneous_ci_high - sci$ci$simultaneous_ci_low)[pos]
		w_pw <- (sci$ci$pointwise_ci_high - sci$ci$pointwise_ci_low)[pos]
		expect_true(all(w_sim >= w_pw - 1e-9), info = st)
	}
})
