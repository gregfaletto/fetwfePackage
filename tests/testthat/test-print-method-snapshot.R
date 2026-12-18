library(testthat)
library(fetwfe)

# Snapshot guardrails for print.<class>() and print.summary.<class>() across
# all four estimators (tests/testthat/_snaps/print-method-snapshot.md).
# Keep two fixtures: pdata has G == d == 2 (which all four estimators can fit),
# while pdata_distinct has distinct N, T, G, d so transposing rows changes output.

pdata <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)

skip_if_not_installed("lme4")
fit_fetwfe <- fetwfe(
	pdata = pdata,
	time_var = "time",
	unit_var = "unit",
	treatment = "treatment",
	response = "y",
	covs = c("cov1", "cov2"),
	verbose = FALSE,
	# Pin to BIC so snapshots do not depend on CV fold selection.
	lambda_selection = "bic"
)

fit_etwfe <- etwfe(
	pdata = pdata,
	time_var = "time",
	unit_var = "unit",
	treatment = "treatment",
	response = "y",
	covs = c("cov1", "cov2"),
	verbose = FALSE
)

fit_betwfe <- betwfe(
	pdata = pdata,
	time_var = "time",
	unit_var = "unit",
	treatment = "treatment",
	response = "y",
	covs = c("cov1", "cov2"),
	verbose = FALSE,
	lambda_selection = "bic"
)

# twfeCovs uses include_event_study = FALSE (no event-study section).
fit_twfecovs <- twfeCovs(
	pdata = pdata,
	time_var = "time",
	unit_var = "unit",
	treatment = "treatment",
	response = "y",
	covs = c("cov1", "cov2"),
	verbose = FALSE
)

# Distinct-dimension fixture (covs = "cov1" gives d = 1 != G = 3).
pdata_distinct <- generate_panel_data(N = 40, T = 6, R = 3, seed = 123)

fit_distinct <- fetwfe(
	pdata = pdata_distinct,
	time_var = "time",
	unit_var = "unit",
	treatment = "treatment",
	response = "y",
	covs = "cov1",
	verbose = FALSE,
	# Keep byte-identical to fit_distinct in test-print-summary-single-source-439.R.
	lambda_selection = "bic"
)

test_that("print.fetwfe output is stable", {
	expect_snapshot(print(fit_fetwfe))
})

test_that("print.summary.fetwfe output is stable", {
	expect_snapshot(print(summary(fit_fetwfe)))
})

test_that("print.fetwfe_etwfe output is stable", {
	expect_snapshot(print(fit_etwfe))
})

test_that("print.summary.fetwfe_etwfe output is stable", {
	expect_snapshot(print(summary(fit_etwfe)))
})

test_that("print.betwfe output is stable", {
	expect_snapshot(print(fit_betwfe))
})

test_that("print.summary.betwfe output is stable", {
	expect_snapshot(print(summary(fit_betwfe)))
})

test_that("print.twfeCovs output is stable", {
	expect_snapshot(print(fit_twfecovs))
})

test_that("print.summary.twfeCovs output is stable", {
	expect_snapshot(print(summary(fit_twfecovs)))
})

test_that("print.fetwfe output is stable on a distinct-dimension fit", {
	expect_snapshot(print(fit_distinct))
})

test_that("print.summary.fetwfe output is stable on a distinct-dimension fit", {
	expect_snapshot(print(summary(fit_distinct)))
})
