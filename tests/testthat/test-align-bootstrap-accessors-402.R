# Bootstrap accessor alignment: debiasedATT(method = "bootstrap") on
# indep_counts fits, and simultaneousCIs() cv_time_budget + $lambda_cv.

skip_on_cran()

# fetwfeWithSimulatedData() forwards indep_counts, yielding a two-sample fit.
.mk402_two_sample_fit <- function() {
	cf <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 3)
	sim <- simulateData(
		cf,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 3
	)
	fetwfeWithSimulatedData(sim, q = 0.5, verbose = FALSE)
}

# High-dim single-sample fit (p > NT) so lambda_c / cv_time_budget are live.
.mk402_highdim_fit <- function() {
	cf <- genCoefs(G = 3, T = 5, d = 22, density = 0.5, eff_size = 2, seed = 1)
	dat <- simulateData(
		cf,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	dat$indep_counts <- NA
	fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5
	)
}

ts_fit_402 <- .mk402_two_sample_fit()
hd_fit_402 <- .mk402_highdim_fit()

test_that("debiasedATT(method='bootstrap') runs on two-sample (indep_counts) fits and returns valid two-sample inference (#402)", {
	expect_true(isTRUE(ts_fit_402$indep_counts_used)) # guard: genuinely two-sample

	alpha <- 0.05
	# Substantive: debiasedATT()'s internal V2 anchor stops on a loading mismatch.
	res <- debiasedATT(
		ts_fit_402,
		method = "bootstrap",
		seed = 1,
		alpha = alpha
	)
	expect_s3_class(res, "debiased_att")
	expect_identical(res$method, "bootstrap")

	expect_gte(res$crit_value, qnorm(1 - alpha / 2))
	expect_equal(
		res$ci_high - res$att,
		res$crit_value * res$se,
		tolerance = 1e-8
	)
	expect_equal(
		res$att - res$ci_low,
		res$crit_value * res$se,
		tolerance = 1e-8
	)
	expect_true(is.finite(res$var_weight) && res$var_weight > 0)
	expect_equal(
		res$se,
		sqrt(res$var_reg + res$var_weight + res$var_means),
		tolerance = 1e-10
	)

	ana <- debiasedATT(ts_fit_402, method = "analytic", alpha = alpha)
	expect_gte((res$ci_high - res$ci_low) - (ana$ci_high - ana$ci_low), -1e-9)

	G <- ts_fit_402$G
	cpo <- ts_fit_402$cohort_probs_overall
	S <- sum(cpo[seq_len(G)])
	a_att_G <- (ts_fit_402$catt_df$estimate - ts_fit_402$att_hat) / S
	psi2 <- as.numeric(fetwfe:::.build_propensity_if(
		cohort_probs_overall = cpo,
		G = G,
		N = ts_fit_402$N,
		T = ts_fit_402$T,
		A = matrix(a_att_G, nrow = G, ncol = 1L)
	))
	n <- ts_fit_402$N * ts_fit_402$T
	expect_equal(sum(psi2^2) / n^2, res$var_weight, tolerance = 1e-6)
})

test_that("simultaneousCIs() validates cv_time_budget (#402)", {
	for (bad in list(-1, 0, NA_real_, c(1, 2), "x")) {
		expect_error(
			simultaneousCIs(ts_fit_402, cv_time_budget = bad),
			"cv_time_budget"
		)
	}
	# Validated even on the analytic path, where cv_time_budget is inert.
	expect_s3_class(
		simultaneousCIs(ts_fit_402, family = "cohort", cv_time_budget = Inf),
		"simultaneous_cis"
	)
})

test_that("cv_time_budget threads from simultaneousCIs() into the band's CV node, and $lambda_cv is surfaced (#402)", {
	# Tiny cv_time_budget forces the theory-scale fallback, which warns and
	# which $lambda_cv records.
	ws <- character(0)
	sc <- withCallingHandlers(
		simultaneousCIs(
			hd_fit_402,
			family = "event_study",
			method = "bootstrap",
			lambda_c = "cv",
			cv_time_budget = 1e-6,
			seed = 1
		),
		warning = function(w) {
			ws <<- c(ws, conditionMessage(w))
			invokeRestart("muffleWarning")
		}
	)
	expect_true(any(grepl("cv_time_budget", ws)))
	expect_s3_class(sc, "simultaneous_cis")
	expect_identical(sc$regime, "high-dimensional")

	expect_true("lambda_cv" %in% names(sc))
	expect_setequal(
		names(sc$lambda_cv),
		c(
			"cv_loss",
			"feasible",
			"mult_grid",
			"fallback",
			"fallback_reason",
			"bailed"
		)
	)
	expect_true(isTRUE(sc$lambda_cv$fallback))
	expect_identical(sc$lambda_cv$fallback_reason, "time")
})

test_that("simultaneousCIs() omits $lambda_cv on a fixed-lambda_c band (#402)", {
	sc_fixed <- simultaneousCIs(
		hd_fit_402,
		family = "event_study",
		method = "bootstrap",
		lambda_c = 1.0,
		seed = 1
	)
	expect_false("lambda_cv" %in% names(sc_fixed))
})
