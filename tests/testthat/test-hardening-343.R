library(testthat)
library(fetwfe)

# check_etwfe_core_inputs() defense-in-depth: public validator gates first,
# so test the core directly (sig_eps_sq = 0 breaks GLS; sig_eps_c_sq = 0 ok).
test_that("check_etwfe_core_inputs() rejects sig_eps_sq = 0, allows sig_eps_c_sq = 0 (#343)", {
	mk <- function(sig_eps_sq = 1, sig_eps_c_sq = 1) {
		fetwfe:::check_etwfe_core_inputs(
			in_sample_counts = c("0" = 2L, "2" = 3L),
			N = 5L,
			T = 3L,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			indep_counts = NA,
			verbose = FALSE,
			alpha = 0.05,
			add_ridge = FALSE
		)
	}
	expect_no_error(mk()) # valid: positive idiosyncratic variance
	expect_error(mk(sig_eps_sq = 0), "sig_eps_sq") # now rejected (was >= 0)
	expect_no_error(mk(sig_eps_c_sq = 0)) # 0 unit-level variance still allowed
})

test_that("twfeCovs() runs with add_ridge + indep_counts together (#343)", {
	cf <- genCoefs(G = 3, T = 4, d = 2, density = 0.5, eff_size = 2, seed = 343)
	sim <- simulateData(
		cf,
		N = 90,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 343
	)
	res <- twfeCovsWithSimulatedData(sim, add_ridge = TRUE)
	expect_s3_class(res, "twfeCovs")
	expect_true(is.finite(res$att_hat))
	expect_true(isTRUE(res$indep_counts_used))

	# Non-vacuity: confirm add_ridge actually changes the combined fit.
	res_noridge <- twfeCovsWithSimulatedData(sim, add_ridge = FALSE)
	expect_true(is.finite(res_noridge$att_hat))
	expect_false(isTRUE(all.equal(res$att_hat, res_noridge$att_hat)))
})
