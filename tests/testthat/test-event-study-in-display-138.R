library(testthat)
library(fetwfe)

# Event-study preview in print() and summary(): summary()$event_study shape
# and ordering, and max_event_times truncation.

.es_display_setup <- function() {
	set.seed(2026)
	coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
	# Continue the ambient RNG set above.
	simulateData(coefs, N = 60, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = NA)
}

test_that("summary() output carries event_study field with eventStudy() shape", {
	sim <- .es_display_setup()
	for (res in list(
		fetwfeWithSimulatedData(sim, lambda_selection = "bic"),
		etwfeWithSimulatedData(sim),
		betwfeWithSimulatedData(sim, lambda_selection = "bic")
	)) {
		s <- summary(res)
		expect_true("event_study" %in% names(s))
		expect_s3_class(s$event_study, "data.frame")
		expect_true(all(
			c(
				"event_time",
				"n_cohorts",
				"estimate",
				"se",
				"ci_low",
				"ci_high",
				"p_value"
			) %in%
				names(s$event_study)
		))
		keys <- names(s)
		expect_true(which(keys == "event_study") > which(keys == "catt"))
		expect_true(
			which(keys == "event_study") < which(keys == "model_info")
		)
	}
})

test_that("max_event_times truncates the event-study preview", {
	sim <- .es_display_setup()
	res <- fetwfeWithSimulatedData(sim, lambda_selection = "bic")
	n_event_times <- nrow(eventStudy(res))
	# Precondition: > 2 event times so max_event_times = 2L truncates.
	expect_gt(n_event_times, 2L)
	out <- capture.output(print(res, max_event_times = 2L))
	joined <- paste(out, collapse = "\n")
	expect_match(joined, "Event-Study Average Treatment Effects")
	expect_match(
		joined,
		sprintf("and %d more event times", n_event_times - 2L)
	)
	out_full <- capture.output(print(res, max_event_times = 100L))
	joined_full <- paste(out_full, collapse = "\n")
	expect_match(joined_full, "Event-Study Average Treatment Effects")
	expect_false(grepl("more event times", joined_full))
})
