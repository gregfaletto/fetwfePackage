library(testthat)
library(fetwfe)

# Supplying only one of sig_eps_sq / sig_eps_c_sq warns that REML re-estimates
# both jointly; shared by all estimators (tested via etwfe() for speed).
test_that("supplying exactly one noise variance warns; both/neither is silent (#266)", {
	skip_if_not_installed("lme4") # the NA path estimates via REML (estOmegaSqrtInv)

	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 1,
		seed = 1
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	base <- list(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs
	)
	warns_of <- function(extra) {
		w <- character(0)
		withCallingHandlers(
			suppressMessages(do.call(etwfe, c(base, extra))),
			warning = function(c) {
				w <<- c(w, conditionMessage(c))
				invokeRestart("muffleWarning")
			}
		)
		w
	}

	w_sq <- warns_of(list(sig_eps_sq = 1, sig_eps_c_sq = NA))
	expect_true(any(grepl("Only one of", w_sq, fixed = TRUE)))
	expect_true(any(grepl("sig_eps_sq = 1", w_sq, fixed = TRUE)))

	w_c <- warns_of(list(sig_eps_sq = NA, sig_eps_c_sq = 0.5))
	expect_true(any(grepl("Only one of", w_c, fixed = TRUE)))
	expect_true(any(grepl("sig_eps_c_sq = 0.5", w_c, fixed = TRUE)))

	expect_false(any(grepl(
		"Only one of",
		warns_of(list(sig_eps_sq = 1, sig_eps_c_sq = 0.5)),
		fixed = TRUE
	)))
	expect_false(any(grepl(
		"Only one of",
		warns_of(list(sig_eps_sq = NA, sig_eps_c_sq = NA)),
		fixed = TRUE
	)))
})
