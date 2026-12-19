# idCohorts() multi-unit balance and absorbing-state violation collection
# and .truncate_violations() boundary checks.

.make_panel <- function(n_good = 3L) {
	good_units <- sprintf("good%02d", seq_len(n_good))
	data.frame(
		unit = rep(good_units, each = 3L),
		time = rep(c(1L, 2L, 3L), times = n_good),
		treat = rep(c(0L, 0L, 0L), times = n_good),
		stringsAsFactors = FALSE
	)
}

.catch_idcohorts <- function(df) {
	tryCatch(
		fetwfe:::idCohorts(
			df = df,
			time_var = "time",
			unit_var = "unit",
			treat_var = "treat"
		),
		error = function(e) conditionMessage(e)
	)
}

test_that(".truncate_violations returns xs unchanged when below max_show", {
	xs <- letters[1:5]
	expect_identical(fetwfe:::.truncate_violations(xs, max_show = 20L), xs)
})

test_that(".truncate_violations truncates and appends '... and N more' when above max_show", {
	xs <- as.character(1:25)
	out <- fetwfe:::.truncate_violations(xs, max_show = 20L)
	expect_equal(length(out), 21L)
	expect_equal(out[1:20], as.character(1:20))
	expect_equal(out[21], "... and 5 more")
})

test_that(".truncate_violations boundary: length equal to max_show returns unchanged", {
	xs <- letters[1:20]
	expect_identical(fetwfe:::.truncate_violations(xs, max_show = 20L), xs)
})

test_that("idCohorts: single balance violation produces canonical-prefix message", {
	df <- .make_panel(n_good = 2L)
	df <- df[!(df$unit == "good01" & df$time == 3L), ]
	err <- .catch_idcohorts(df)
	expect_match(err, "Panel does not appear to be balanced")
	expect_match(err, "good01 has 2 observations", fixed = TRUE)
})

test_that("idCohorts: 3 balance violations reported together (lex-ordered)", {
	# "unit10" < "unit2" makes lexicographic (not numeric) sort order observable.
	df <- rbind(
		data.frame(
			unit = rep(c("unit2", "unit3", "unit10"), each = 3L),
			time = rep(c(1L, 2L, 3L), times = 3L),
			treat = 0L
		),
		data.frame(
			unit = "good01",
			time = 1L:3L,
			treat = 0L
		),
		stringsAsFactors = FALSE
	)
	df <- df[!(df$unit == "unit2" & df$time == 3L), ]
	df <- df[!(df$unit == "unit3" & df$time == 3L), ]
	df <- df[!(df$unit == "unit10" & df$time == 3L), ]
	err <- .catch_idcohorts(df)
	expect_match(err, "unit2 has 2 observations", fixed = TRUE)
	expect_match(err, "unit3 has 2 observations", fixed = TRUE)
	expect_match(err, "unit10 has 2 observations", fixed = TRUE)
	pos_10 <- regexpr("unit10 has", err, fixed = TRUE)
	pos_2 <- regexpr("unit2 has", err, fixed = TRUE)
	pos_3 <- regexpr("unit3 has", err, fixed = TRUE)
	expect_true(pos_10 < pos_2)
	expect_true(pos_2 < pos_3)
})

test_that("idCohorts: multiple absorbing-state violations reported together", {
	df <- data.frame(
		unit = rep(c("absA", "absB", "good01"), each = 3L),
		time = rep(c(1L, 2L, 3L), times = 3L),
		treat = c(0L, 1L, 0L, 0L, 1L, 0L, 0L, 0L, 0L),
		stringsAsFactors = FALSE
	)
	err <- .catch_idcohorts(df)
	expect_match(err, "Treatment does not appear to be an absorbing state")
	expect_match(err, "absA")
	expect_match(err, "absB")
	expect_false(grepl("good01", err, fixed = TRUE))
})

test_that("idCohorts: balance + absorbing violations both surfaced in one message", {
	df <- data.frame(
		unit = rep(c("badA", "badB", "good01"), each = 3L),
		time = rep(c(1L, 2L, 3L), times = 3L),
		treat = c(0L, 0L, 0L, 0L, 1L, 0L, 0L, 0L, 0L),
		stringsAsFactors = FALSE
	)
	df <- df[!(df$unit == "badA" & df$time == 3L), ]
	err <- .catch_idcohorts(df)
	expect_match(err, "Panel does not appear to be balanced")
	expect_match(err, "badA has 2 observations", fixed = TRUE)
	expect_match(err, "Treatment does not appear to be an absorbing state")
	expect_match(err, "badB")
})

test_that("idCohorts: duplicate-time-period unit flagged alongside missing-period unit (issue #75)", {
	# dup01 has nrow == T with only 2 distinct periods (isolates duplicate-time check).
	df <- data.frame(
		unit = c(
			rep("good01", 3),
			"dup01",
			"dup01",
			"dup01",
			"miss01",
			"miss01"
		),
		time = c(1L, 2L, 3L, 1L, 2L, 2L, 1L, 2L),
		treat = 0L,
		stringsAsFactors = FALSE
	)
	err <- .catch_idcohorts(df)
	expect_match(err, "Panel does not appear to be balanced")
	expect_match(
		err,
		"dup01 has 3 observations (2 distinct time periods)",
		fixed = TRUE
	)
	expect_match(
		err,
		"miss01 has 2 observations (2 distinct time periods)",
		fixed = TRUE
	)
	expect_false(grepl("good01", err, fixed = TRUE))
})

test_that("idCohorts: more than 20 balance violations are truncated to 20 + summary", {
	n_bad <- 25L
	unit_names <- sprintf("u%03d", seq_len(n_bad + 1L))
	df <- data.frame(
		unit = rep(unit_names, each = 3L),
		time = rep(c(1L, 2L, 3L), times = length(unit_names)),
		treat = 0L,
		stringsAsFactors = FALSE
	)
	bad_units <- unit_names[seq_len(n_bad)]
	df <- df[!(df$unit %in% bad_units & df$time == 3L), ]
	err <- .catch_idcohorts(df)
	expect_match(err, "Panel does not appear to be balanced")
	expect_match(err, "... and 5 more", fixed = TRUE)
	expect_match(err, "u001 has 2 observations", fixed = TRUE)
	expect_match(err, "u020 has 2 observations", fixed = TRUE)
	expect_false(grepl("u025 has 2 observations", err, fixed = TRUE))
})
