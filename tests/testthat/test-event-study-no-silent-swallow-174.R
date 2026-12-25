library(testthat)
library(fetwfe)

# eventStudy() errors on mutated fits must propagate through print() and
# summary() rather than being swallowed.

.no_swallow_setup <- function() {
	set.seed(2026)
	coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
	# Continue the ambient RNG set above.
	simulateData(coefs, N = 60, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = NA)
}

# eventStudy()'s validator catches missing slots before .event_study_core() stops.

test_that("print(res) propagates eventStudy() error for ETWFE (no silent swallow)", {
	sim <- .no_swallow_setup()
	res <- etwfeWithSimulatedData(sim)
	res$cohort_probs_overall <- NULL
	expect_error(
		print(res),
		"Missing slot.s.: cohort_probs_overall"
	)
})

test_that("summary(res) propagates eventStudy() error for ETWFE (no silent swallow)", {
	sim <- .no_swallow_setup()
	res <- etwfeWithSimulatedData(sim)
	res$cohort_probs_overall <- NULL
	expect_error(
		summary(res),
		"Missing slot.s.: cohort_probs_overall"
	)
})

test_that("print(res) propagates eventStudy() error for FETWFE (no silent swallow)", {
	sim <- .no_swallow_setup()
	res <- fetwfeWithSimulatedData(sim, q = 0.5, lambda_selection = "bic")
	res$internal$theta_hat <- NULL
	expect_error(
		print(res),
		"Missing slot.s.: theta_hat"
	)
})

test_that("summary(res) propagates eventStudy() error for FETWFE (no silent swallow)", {
	sim <- .no_swallow_setup()
	res <- fetwfeWithSimulatedData(sim, q = 0.5, lambda_selection = "bic")
	res$internal$theta_hat <- NULL
	expect_error(
		summary(res),
		"Missing slot.s.: theta_hat"
	)
})

test_that("print(res) propagates eventStudy() error for BETWFE (no silent swallow)", {
	sim <- .no_swallow_setup()
	res <- betwfeWithSimulatedData(sim, q = 0.5, lambda_selection = "bic")
	res$cohort_probs_overall <- NULL
	expect_error(
		print(res),
		"Missing slot.s.: cohort_probs_overall"
	)
})
