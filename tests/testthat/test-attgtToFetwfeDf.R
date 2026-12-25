# Tests for attgtToFetwfeDf()

library(testthat)

make_simple_df <- function() {
	grid <- expand.grid(
		county = 1:3,
		year = 2000:2002
	)

	transform(
		grid,
		first.treat = ifelse(county == 3, 2001, 0),
		lemp = rnorm(nrow(grid)),
		lpop = rnorm(nrow(grid))
	)
}

test_that("basic happy path works", {
	df <- make_simple_df()
	tidy <- attgtToFetwfeDf(
		data = df,
		yname = "lemp",
		tname = "year",
		idname = "county",
		gname = "first.treat",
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
	dup <- rbind(df, df[1, ])
	expect_error(
		attgtToFetwfeDf(dup, "lemp", "year", "county", "first.treat"),
		"pair must appear at most once"
	)
})

test_that("non‑constant gname within unit triggers error", {
	df <- make_simple_df()
	df$first.treat[df$county == 2 & df$year == 2002] <- 2002
	expect_error(
		attgtToFetwfeDf(df, "lemp", "year", "county", "first.treat"),
		"irreversible treatment"
	)
})

test_that("dropping first‑period treated units", {
	df <- make_simple_df()
	df$first.treat[df$county == 1] <- 2000 # treated from first period
	tidy <- attgtToFetwfeDf(df, "lemp", "year", "county", "first.treat")
	expect_false(any(tidy$unit_var == "1"))
})

test_that("missing columns are caught", {
	df <- make_simple_df()[, -which(names(make_simple_df()) == "lemp")]
	expect_error(
		attgtToFetwfeDf(df, "lemp", "year", "county", "first.treat"),
		"Column(s) not found",
		fixed = TRUE
	)
})

test_that("inputs that would be silently recoded are rejected (#609)", {
	df <- make_simple_df()
	convert <- function(data, ...) {
		attgtToFetwfeDf(data, "lemp", "year", "county", "first.treat", ...)
	}
	for (col in c("year", "first.treat", "lemp")) {
		bad <- df
		bad[[col]] <- factor(bad[[col]])
		expect_error(convert(bad), "must not be a factor")
	}

	for (id in c(NA, NaN)) {
		bad <- df
		bad$county[bad$county == 1] <- id
		expect_error(convert(bad), "Missing values in `county`")
	}

	for (g in c(-Inf, -3, -0.5)) {
		bad <- df
		bad$first.treat[bad$county == 1] <- g
		for (drop in c(TRUE, FALSE)) {
			expect_error(
				convert(bad, drop_first_period_treated = drop),
				"negative values"
			)
		}
	}

	bad <- df
	bad$first.treat[bad$county == 1] <- NA
	expect_error(convert(bad), "Missing values in `first.treat`")

	early <- df
	early$first.treat[early$county == 1] <- 2000
	kept <- convert(early, drop_first_period_treated = FALSE)
	expect_equal(kept$treatment[kept$unit_var == "1"], c(1L, 1L, 1L))

	bad <- df
	bad$response <- bad$lpop
	expect_error(convert(bad, covars = "response"), "must be distinct")
	expect_error(
		convert(
			df,
			out_names = list(
				time = "a",
				unit = "a",
				treatment = "treatment",
				response = "response"
			)
		),
		"must be distinct"
	)
})

test_that("a text cohort gives the same result as a numeric one (#609)", {
	df <- make_simple_df()
	text <- df
	# As text, " 2001" can sort before "0" and look negative.
	text$first.treat <- paste0(" ", text$first.treat)
	expect_equal(
		attgtToFetwfeDf(text, "lemp", "year", "county", "first.treat"),
		attgtToFetwfeDf(df, "lemp", "year", "county", "first.treat")
	)
})

test_that("a fractional cohort may not change the treated periods (#682)", {
	convert <- function(data) {
		attgtToFetwfeDf(data, "lemp", "year", "county", "first.treat")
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
