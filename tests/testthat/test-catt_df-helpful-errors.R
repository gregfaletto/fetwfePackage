# Helpful-error S3 methods on catt_df ([[, $, [, and replacement forms)
# intercepting pre-1.11.0 column names.

library(testthat)
library(fetwfe)

.make_catt_df <- function() {
	out <- data.frame(
		cohort = c("2", "3", "4"),
		estimate = c(0.1, 0.2, 0.3),
		se = c(0.05, 0.06, 0.07),
		ci_low = c(0.0, 0.08, 0.16),
		ci_high = c(0.2, 0.32, 0.44),
		p_value = c(0.04, 0.01, 0.005),
		selected = c(TRUE, TRUE, TRUE),
		stringsAsFactors = FALSE
	)
	class(out) <- c("catt_df", "data.frame")
	out
}

.old_names <- c(
	"Cohort",
	"Estimated TE",
	"SE",
	"ConfIntLow",
	"ConfIntHigh",
	"P_value"
)

.new_names <- c(
	"cohort",
	"estimate",
	"se",
	"ci_low",
	"ci_high",
	"p_value"
)

test_that(".catt_df_rename_map maps the historical names to the new names", {
	expect_identical(names(fetwfe:::.catt_df_rename_map), .old_names)
	expect_identical(unname(fetwfe:::.catt_df_rename_map), .new_names)
})

test_that("catt_df objects are data.frames AND carry the catt_df class", {
	df <- .make_catt_df()
	expect_true(is.data.frame(df))
	expect_s3_class(df, "catt_df")
	expect_s3_class(df, "data.frame")
})

test_that("[[<old name>] fires helpful error on every renamed column", {
	df <- .make_catt_df()
	for (i in seq_along(.old_names)) {
		old <- .old_names[[i]]
		new <- .new_names[[i]]
		expect_error(
			df[[old]],
			sprintf("`%s` was renamed to `%s` in fetwfe 1.11.0", old, new),
			fixed = TRUE
		)
	}
})

test_that("$<old name> fires helpful error on every renamed column", {
	df <- .make_catt_df()
	for (i in seq_along(.old_names)) {
		old <- .old_names[[i]]
		new <- .new_names[[i]]
		# eval(substitute(...)) handles spaces in old names like "Estimated TE".
		call <- substitute(df$X, list(X = as.name(old)))
		expect_error(
			eval(call),
			sprintf("`%s` was renamed to `%s` in fetwfe 1.11.0", old, new),
			fixed = TRUE
		)
	}
})

test_that("[<old name>] (one-index column selection) fires helpful error", {
	df <- .make_catt_df()
	for (i in seq_along(.old_names)) {
		old <- .old_names[[i]]
		new <- .new_names[[i]]
		expect_error(
			df[old],
			sprintf("`%s` was renamed to `%s` in fetwfe 1.11.0", old, new),
			fixed = TRUE
		)
	}
})

test_that("[, <old name>] (two-index column selection) fires helpful error", {
	df <- .make_catt_df()
	for (i in seq_along(.old_names)) {
		old <- .old_names[[i]]
		new <- .new_names[[i]]
		expect_error(
			df[, old],
			sprintf("`%s` was renamed to `%s` in fetwfe 1.11.0", old, new),
			fixed = TRUE
		)
	}
})

test_that("[[<old name>]] <- v fires helpful error on every renamed column", {
	df <- .make_catt_df()
	for (i in seq_along(.old_names)) {
		old <- .old_names[[i]]
		new <- .new_names[[i]]
		expect_error(
			df[[old]] <- 1:3,
			sprintf("`%s` was renamed to `%s` in fetwfe 1.11.0", old, new),
			fixed = TRUE
		)
	}
})

test_that("$<old name> <- v fires helpful error on every renamed column", {
	df <- .make_catt_df()
	for (i in seq_along(.old_names)) {
		old <- .old_names[[i]]
		new <- .new_names[[i]]
		call <- substitute(df$X <- 1:3, list(X = as.name(old)))
		expect_error(
			eval(call),
			sprintf("`%s` was renamed to `%s` in fetwfe 1.11.0", old, new),
			fixed = TRUE
		)
	}
})

test_that("[<old name>] <- v (one-index col assign) fires helpful error", {
	df <- .make_catt_df()
	for (i in seq_along(.old_names)) {
		old <- .old_names[[i]]
		new <- .new_names[[i]]
		expect_error(
			df[old] <- 1:3,
			sprintf("`%s` was renamed to `%s` in fetwfe 1.11.0", old, new),
			fixed = TRUE
		)
	}
})

test_that("[, <old name>] <- v (two-index col assign) fires helpful error", {
	df <- .make_catt_df()
	for (i in seq_along(.old_names)) {
		old <- .old_names[[i]]
		new <- .new_names[[i]]
		expect_error(
			df[, old] <- 1:3,
			sprintf("`%s` was renamed to `%s` in fetwfe 1.11.0", old, new),
			fixed = TRUE
		)
	}
})

test_that("[[<new name>]] <- v assigns the column without firing", {
	df <- .make_catt_df()
	df[["estimate"]] <- c(7.7, 8.8, 9.9)
	expect_equal(df[["estimate"]], c(7.7, 8.8, 9.9))
	df[["new_col"]] <- 1:3
	expect_equal(df[["new_col"]], 1:3)
})

test_that("$<new name> <- v assigns the column without firing", {
	df <- .make_catt_df()
	df$estimate <- c(7.7, 8.8, 9.9)
	expect_equal(df$estimate, c(7.7, 8.8, 9.9))
	df$new_col <- 1:3
	expect_equal(df$new_col, 1:3)
})

test_that("[<new name>] <- v and [, <new name>] <- v assign without firing", {
	df <- .make_catt_df()
	df["estimate"] <- c(7.7, 8.8, 9.9)
	expect_equal(df[["estimate"]], c(7.7, 8.8, 9.9))
	df[, "estimate"] <- c(1.1, 2.2, 3.3)
	expect_equal(df[["estimate"]], c(1.1, 2.2, 3.3))
})

test_that("row-only assignment df[i, ] <- v does NOT fire the helpful error", {
	df <- .make_catt_df()
	# Row-only assignment (nargs() == 4 with j missing) must fall through.
	df[1, ] <- list("99", 99, 9, 9, 9, 9, FALSE)
	expect_equal(df$cohort[1], "99")
	expect_equal(df$estimate[1], 99)
})

test_that("numeric column assignment df[, k] <- v does NOT fire", {
	df <- .make_catt_df()
	df[, 2] <- c(11.1, 22.2, 33.3)
	expect_equal(df$estimate, c(11.1, 22.2, 33.3))
	df[[2]] <- c(44.4, 55.5, 66.6)
	expect_equal(df$estimate, c(44.4, 55.5, 66.6))
})

test_that("[[<new name>] returns the column unchanged", {
	df <- .make_catt_df()
	expect_equal(df[["estimate"]], c(0.1, 0.2, 0.3))
	expect_equal(df[["se"]], c(0.05, 0.06, 0.07))
	expect_equal(df[["cohort"]], c("2", "3", "4"))
	expect_equal(df[["p_value"]], c(0.04, 0.01, 0.005))
})

test_that("$<new name> returns the column unchanged", {
	df <- .make_catt_df()
	expect_equal(df$estimate, c(0.1, 0.2, 0.3))
	expect_equal(df$se, c(0.05, 0.06, 0.07))
	expect_equal(df$cohort, c("2", "3", "4"))
	expect_equal(df$p_value, c(0.04, 0.01, 0.005))
})

test_that("[<new name>] returns the column-frame unchanged", {
	df <- .make_catt_df()
	out <- df["estimate"]
	expect_s3_class(out, "data.frame")
	expect_equal(names(out), "estimate")
	expect_equal(out[[1]], c(0.1, 0.2, 0.3))
})

test_that("[, <new name>] returns the column vector unchanged", {
	df <- .make_catt_df()
	expect_equal(df[, "estimate"], c(0.1, 0.2, 0.3))
})

test_that("row-only access does NOT fire the helpful error", {
	df <- .make_catt_df()
	out <- df[1, ]
	expect_s3_class(out, "data.frame")
	expect_equal(nrow(out), 1L)
	expect_equal(out$cohort, "2")
})

test_that("numeric column selection does NOT fire the helpful error", {
	df <- .make_catt_df()
	expect_equal(df[, 2], c(0.1, 0.2, 0.3))
	expect_equal(df[[2]], c(0.1, 0.2, 0.3))
})

test_that("multi-column new-name selection does NOT fire the helpful error", {
	df <- .make_catt_df()
	out <- df[, c("cohort", "estimate")]
	expect_named(out, c("cohort", "estimate"))
})

test_that("print(catt_df) dispatches to print.data.frame and includes the snake_case column names", {
	df <- .make_catt_df()
	out <- paste(capture.output(print(df)), collapse = "\n")
	expect_match(out, "cohort", fixed = TRUE)
	expect_match(out, "estimate", fixed = TRUE)
	expect_match(out, "p_value", fixed = TRUE)
	expect_false(grepl("Estimated TE", out, fixed = TRUE))
	expect_false(grepl("ConfIntLow", out, fixed = TRUE))
	expect_false(grepl("ConfIntHigh", out, fixed = TRUE))
})

test_that("fetwfe()$catt_df carries class catt_df and the snake_case columns", {
	set.seed(2026)
	coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
	# seed = NA uses the ambient RNG without the seed = NULL warning.
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	res <- fetwfeWithSimulatedData(sim, verbose = FALSE)
	expect_s3_class(res$catt_df, "catt_df")
	expect_s3_class(res$catt_df, "data.frame")
	expect_named(
		res$catt_df,
		c(
			"cohort",
			"estimate",
			"se",
			"ci_low",
			"ci_high",
			"p_value",
			"selected"
		)
	)
})

test_that("etwfe()$catt_df carries class catt_df and the snake_case columns (no `selected`)", {
	set.seed(2026)
	coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
	# seed = NA uses the ambient RNG without the seed = NULL warning.
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	res <- etwfeWithSimulatedData(sim, verbose = FALSE)
	expect_s3_class(res$catt_df, "catt_df")
	expect_s3_class(res$catt_df, "data.frame")
	expect_named(
		res$catt_df,
		c("cohort", "estimate", "se", "ci_low", "ci_high", "p_value")
	)
})
