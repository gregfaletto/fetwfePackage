library(testthat)
library(fetwfe)

# print.twfeCovs() exposes max_event_times like sibling print methods, ignores
# it (no event-study section), and does not double-bind into the print helper.
test_that("print.twfeCovs() accepts max_event_times without erroring (#267)", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)
	tc <- twfeCovs(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)

	expect_true(
		"max_event_times" %in% names(formals(getS3method("print", "twfeCovs")))
	)
	expect_no_error(invisible(capture.output(print(tc, max_event_times = 5))))
	expect_no_error(invisible(capture.output(print(tc, max_cohorts = 2))))
	expect_no_error(invisible(capture.output(print(tc))))
})
