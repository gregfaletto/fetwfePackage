# Tests for etwfeToFetwfeDf()

library(testthat)

make_simple_df <- function() {
	grid <- expand.grid(
		county = 1:3,
		year = 2000:2002
	)

	transform(
		grid,
		first.treat = ifelse(county == 3, 2001, 0), # unit 3 treated from 2001
		lemp = rnorm(nrow(grid)),
		lpop = rnorm(nrow(grid))
	)
}

test_that("basic happy path works", {
	df <- make_simple_df()

	tidy <- etwfeToFetwfeDf(
		data = df,
		yvar = "lemp",
		tvar = "year",
		idvar = "county",
		gvar = "first.treat",
		covars = c("lpop")
	)

	expect_s3_class(tidy, "data.frame")
	expect_named(
		tidy,
		c("time_var", "unit_var", "treatment", "response", "lpop")
	)

	expect_true(all(tidy$time_var == as.integer(tidy$time_var)))
	expect_true(all(tidy$treatment %in% 0:1))

	unit3 <- subset(tidy, unit_var == "3")
	expect_equal(unit3$treatment, c(0L, 1L, 1L))
})

test_that("duplicate (id,time) rows error", {
	df <- make_simple_df()
	dup <- rbind(df, df[1, ]) # add a duplicate row

	expect_error(
		etwfeToFetwfeDf(dup, "lemp", "year", "county", "first.treat"),
		"pair must appear at most once"
	)
})

test_that("non-constant gvar within unit triggers error", {
	df <- make_simple_df()
	df$first.treat[df$county == 2 & df$year == 2002] <- 2002

	expect_error(
		etwfeToFetwfeDf(df, "lemp", "year", "county", "first.treat"),
		"irreversible treatment"
	)
})

test_that("dropping first-period treated units works", {
	df <- make_simple_df()
	df$first.treat[df$county == 1] <- 2000 # unit 1 treated from first period

	tidy <- etwfeToFetwfeDf(df, "lemp", "year", "county", "first.treat")
	expect_false(any(tidy$unit_var == "1"))
})

test_that("missing columns are caught", {
	df <- make_simple_df()[, -which(names(make_simple_df()) == "lemp")]

	expect_error(
		etwfeToFetwfeDf(df, "lemp", "year", "county", "first.treat"),
		"Column\\(s\\) not found"
	)
})

test_that("custom out_names are respected", {
	df <- make_simple_df()

	custom_names <- list(
		time = "yr",
		unit = "id",
		treatment = "D",
		response = "outcome"
	)

	tidy <- etwfeToFetwfeDf(
		data = df,
		yvar = "lemp",
		tvar = "year",
		idvar = "county",
		gvar = "first.treat",
		out_names = custom_names
	)

	expect_named(tidy, unlist(custom_names, use.names = FALSE))
	expect_identical(names(tidy)[1:4], unlist(custom_names, use.names = FALSE))
})

test_that("factor years and a -Inf cohort are rejected (#609)", {
	convert <- function(data) {
		etwfeToFetwfeDf(data, "lemp", "year", "county", "first.treat")
	}
	bad <- make_simple_df()
	bad$year <- factor(bad$year)
	expect_error(convert(bad), "`year` must not be a factor")

	bad <- make_simple_df()
	bad$first.treat[bad$county == 1] <- -Inf
	expect_error(convert(bad), "negative values")
})

test_that("a fractional cohort may not change the treated periods (#682)", {
	convert <- function(data) {
		etwfeToFetwfeDf(data, "lemp", "year", "county", "first.treat")
	}
	df <- make_simple_df()
	bad <- df
	bad$first.treat[bad$county == 3] <- 2001.5
	expect_error(convert(bad), "`first.treat` has fractional values")

	# Mid-year periods and cohorts keep the same indicator.
	mid <- df
	mid$year <- mid$year + 0.5
	mid$first.treat[mid$county == 3] <- 2001.5
	expect_equal(convert(mid), convert(df))

	# Quarterly periods: the time column is the problem, not the cohort.
	quarterly <- data.frame(
		county = rep(1:4, each = 8),
		year = rep(2001 + 0:7 / 4, 4),
		first.treat = rep(c(2001.5, 2002, 0, 0), each = 8),
		lemp = seq_len(32)
	)
	expect_error(convert(quarterly), "found duplicates")

	# as.integer("NaN") is 0 on some platforms, where the older check for
	# missing values does not find it.
	for (col in c("year", "first.treat")) {
		nan <- df
		nan[[col]] <- as.character(nan[[col]])
		nan[[col]][nan$county == nan$county[1]][1] <- "NaN"
		expect_error(suppressWarnings(convert(nan)), "Missing values in")
	}
})
