# eventStudy() unsupported-class error and .validate_in_sample_counts_named_unique().

test_that("eventStudy() dispatch error echoes the offending class (#325 item 4)", {
	expect_error(
		eventStudy(42L),
		"eventStudy\\(\\) requires a fitted object from.*Got class: integer",
		fixed = FALSE
	)
	expect_error(
		eventStudy(structure(list(), class = "lm")),
		"Got class: lm",
		fixed = FALSE
	)
})

test_that(".validate_in_sample_counts_named_unique enforces named + unique (#325 item 3)", {
	validate <- fetwfe:::.validate_in_sample_counts_named_unique
	msg <- "must have all unique named entries"

	expect_silent(validate(c(a = 5L, b = 3L, c = 2L)))
	expect_null(validate(c(a = 5L, b = 3L)))

	# Unnamed/duplicate names error; a single "" among named entries is not caught.
	expect_error(validate(c(5L, 3L, 2L)), msg)
	expect_error(validate(c(a = 5L, a = 3L)), msg)
})
