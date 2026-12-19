# OLS guardrails for etwfe() and twfeCovs(): informative rank-deficiency error
# on collinear covariates, and the d + 1 per-cohort gate kept for etwfe().

.mk_panel_395 <- function(cohort_of_unit, T = 4L, collinear = FALSE, seed = 1) {
	set.seed(seed)
	rows <- list()
	for (i in seq_along(cohort_of_unit)) {
		g <- cohort_of_unit[i]
		x1 <- stats::rnorm(1)
		for (t in 1:T) {
			treat <- as.integer(g > 0 & t >= g)
			row <- data.frame(
				unit = sprintf("u%02d", i),
				year = t,
				treat = treat,
				x1 = x1
			)
			if (collinear) {
				row$x2 <- 2 * x1
			}
			row$y <- 0.3 * t + 1.5 * treat + 0.5 * x1 + stats::rnorm(1, 0, 0.3)
			rows[[length(rows) + 1L]] <- row
		}
	}
	do.call(rbind, rows)
}

test_that("collinear covariates yield an informative rank-deficiency error, not a bare assertion (#395)", {
	skip_if_not_installed("lme4")
	# 4 units/cohort (>= d + 1 = 3) bypasses the d + 1 gate so lm() aliases x2.
	df <- .mk_panel_395(c(rep(0L, 4), rep(2L, 4), rep(3L, 4)), collinear = TRUE)
	args <- list(
		pdata = df,
		time_var = "year",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		covs = c("x1", "x2"),
		verbose = FALSE
	)
	expect_error(do.call(etwfe, args), "rank-deficient")
	expect_error(do.call(twfeCovs, args), "rank-deficient")
	expect_s3_class(do.call(fetwfe, c(args, list(q = 0.5))), "fetwfe")
})

test_that("the d+1-per-cohort gate still fires for etwfe() (its full design needs it) (#395)", {
	df <- .mk_panel_395(c(rep(0L, 4), rep(2L, 6), 3L), T = 4L, seed = 2)
	expect_error(
		etwfe(
			pdata = df,
			time_var = "year",
			unit_var = "unit",
			treatment = "treat",
			response = "y",
			covs = "x1",
			verbose = FALSE
		),
		"fewer than d \\+ 1 units"
	)
})
