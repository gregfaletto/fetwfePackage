library(testthat)
library(fetwfe)

# Snapshot guardrails for input-validation error messages across all four
# estimator entry points (tests/testthat/_snaps/estimator-entry-snapshot.md).

# 4 units x 3 periods: U1 never treated, U2/U3 cohort 2, U4 cohort 3.
.build_valid_panel <- function() {
	data.frame(
		unit = rep(c("U1", "U2", "U3", "U4"), each = 3),
		time = rep(1L:3L, 4),
		treat = c(
			0L,
			0L,
			0L, # U1: never
			0L,
			1L,
			1L, # U2: cohort 2
			0L,
			1L,
			1L, # U3: cohort 2
			0L,
			0L,
			1L # U4: cohort 3
		),
		y = as.numeric(1:12),
		stringsAsFactors = FALSE
	)
}

.capture_entry_point_errors <- function(
	args,
	estimators = c(
		"fetwfe",
		"etwfe",
		"betwfe",
		"twfeCovs"
	)
) {
	fns <- list(
		fetwfe = fetwfe,
		etwfe = etwfe,
		betwfe = betwfe,
		twfeCovs = twfeCovs
	)
	out <- list()
	for (est in estimators) {
		out[[est]] <- tryCatch(
			do.call(fns[[est]], args),
			error = function(e) conditionMessage(e)
		)
	}
	out
}

test_that("entry-point error: pdata[[time_var]] not integer (#79 PR A)", {
	pdata <- .build_valid_panel()
	pdata$time <- as.numeric(pdata$time)
	args <- list(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treat",
		response = "y"
	)
	msgs <- .capture_entry_point_errors(args)

	expect_identical(msgs$fetwfe, msgs$etwfe)
	expect_identical(msgs$etwfe, msgs$betwfe)
	expect_identical(msgs$betwfe, msgs$twfeCovs)

	expect_snapshot(cat(msgs$fetwfe))
})

test_that("entry-point error: time_var not a column (#79 PR A)", {
	pdata <- .build_valid_panel()
	args <- list(
		pdata = pdata,
		time_var = "nonexistent",
		unit_var = "unit",
		treatment = "treat",
		response = "y"
	)
	msgs <- .capture_entry_point_errors(args)

	expect_identical(msgs$fetwfe, msgs$etwfe)
	expect_identical(msgs$etwfe, msgs$betwfe)
	expect_identical(msgs$betwfe, msgs$twfeCovs)

	expect_snapshot(cat(msgs$fetwfe))
})

test_that("entry-point error: time_var not character (#79 PR A)", {
	pdata <- .build_valid_panel()
	args <- list(
		pdata = pdata,
		time_var = 42L,
		unit_var = "unit",
		treatment = "treat",
		response = "y"
	)
	msgs <- .capture_entry_point_errors(args)

	expect_identical(msgs$fetwfe, msgs$etwfe)
	expect_identical(msgs$etwfe, msgs$betwfe)
	expect_identical(msgs$betwfe, msgs$twfeCovs)

	expect_snapshot(cat(msgs$fetwfe))
})

test_that("entry-point error: verbose not logical (#79 PR A)", {
	pdata <- .build_valid_panel()
	args <- list(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		verbose = "yes"
	)
	msgs <- .capture_entry_point_errors(args)

	expect_identical(msgs$fetwfe, msgs$etwfe)
	expect_identical(msgs$etwfe, msgs$betwfe)
	expect_identical(msgs$betwfe, msgs$twfeCovs)

	expect_snapshot(cat(msgs$fetwfe))
})

test_that("entry-point error: alpha out of range (#79 PR A)", {
	pdata <- .build_valid_panel()
	args <- list(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		alpha = -0.1
	)
	msgs <- .capture_entry_point_errors(args)

	expect_identical(msgs$fetwfe, msgs$etwfe)
	expect_identical(msgs$etwfe, msgs$betwfe)
	expect_identical(msgs$betwfe, msgs$twfeCovs)

	expect_snapshot(cat(msgs$fetwfe))
})

test_that("entry-point error: fetwfe + betwfe q out of range (#79 PR A)", {
	pdata <- .build_valid_panel()
	args <- list(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		q = -1
	)
	msgs <- .capture_entry_point_errors(
		args,
		estimators = c("fetwfe", "betwfe")
	)

	expect_identical(msgs$fetwfe, msgs$betwfe)

	expect_snapshot(cat(msgs$fetwfe))
})

test_that("entry-point error: NULL inputs produce clean multi-arg message (#84)", {
	pdata <- .build_valid_panel()
	args <- list(
		pdata = pdata,
		time_var = NULL,
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		verbose = NULL
	)
	msgs <- .capture_entry_point_errors(args)

	expect_identical(msgs$fetwfe, msgs$etwfe)
	expect_identical(msgs$etwfe, msgs$betwfe)
	expect_identical(msgs$betwfe, msgs$twfeCovs)

	expect_match(msgs$fetwfe, "time_var must be a single character")
	expect_match(msgs$fetwfe, "verbose must be a single logical")
	expect_match(msgs$fetwfe, "^Invalid inputs:")
	expect_match(msgs$fetwfe, "NULL")
	expect_match(msgs$fetwfe, "length 0")
})
