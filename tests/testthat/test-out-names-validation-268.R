library(testthat)
library(fetwfe)

# Malformed out_names must error with the four-name list contract (including
# a named character vector, which fails $ indexing despite having all 4 names).
test_that("malformed out_names errors with the four-name contract message (#268)", {
	df <- data.frame(
		county = rep(1:3, each = 3),
		year = rep(2000:2002, times = 3),
		first.treat = rep(c(0L, 0L, 2001L), each = 3),
		lemp = as.numeric(1:9)
	)
	call_with <- function(on) {
		etwfeToFetwfeDf(
			data = df,
			yvar = "lemp",
			tvar = "year",
			idvar = "county",
			gvar = "first.treat",
			out_names = on
		)
	}
	msg <- "must be a list containing the four names"

	expect_error(
		call_with(list(time = "t", unit = "u", treatment = "tr")),
		msg,
		fixed = TRUE
	)
	expect_error(
		call_with(list(time = "t", unit = "u", treat = "tr", response = "r")),
		msg,
		fixed = TRUE
	)
	expect_error(
		call_with(c(time = "t", unit = "u", treatment = "tr", response = "r")),
		msg,
		fixed = TRUE
	)

	# Valid list must not trigger the out_names error (later panel errors allowed).
	good_err <- tryCatch(
		{
			call_with(list(
				time = "time_var",
				unit = "unit_var",
				treatment = "treatment",
				response = "response"
			))
			NA_character_
		},
		error = function(e) conditionMessage(e)
	)
	expect_false(isTRUE(grepl(msg, good_err, fixed = TRUE)))
})
