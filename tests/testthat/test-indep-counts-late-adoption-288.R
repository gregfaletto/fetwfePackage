# indep_counts with late-adopting cohorts (adoption > period 2): cohort-name
# propagation, legacy unnamed-fit fallback via catt_df, and re-weighting.

skip_on_cran()

# Cohorts adopt at t = 6..9 in 1..11 (earliest > 2 so getFirstInds() fails).
.make_late_adoption_panel <- function() {
	set.seed(11)
	cohort_of_unit <- c(
		rep(0L, 22),
		rep(6L, 8),
		rep(7L, 7),
		rep(8L, 6),
		rep(9L, 9)
	) # N = 52
	N <- length(cohort_of_unit)
	T <- 11L
	pdata <- do.call(
		rbind,
		lapply(seq_len(N), function(i) {
			g <- cohort_of_unit[i]
			treated <- as.integer(g > 0 & (1:T) >= g)
			data.frame(
				unit = sprintf("u%02d", i),
				year = 1:T,
				treat = treated,
				y = 0.5 *
					i /
					N +
					0.3 * (1:T) / T +
					0.8 * treated +
					rnorm(T, 0, 0.5),
				stringsAsFactors = FALSE
			)
		})
	)
	# Cohort order c(never, 6, 7, 8, 9), matching in-sample counts.
	ic <- as.integer(table(factor(cohort_of_unit, levels = c(0, 6, 7, 8, 9))))
	list(pdata = pdata, indep_counts = ic)
}

.fit_estimator <- function(estimator, pdata, indep_counts = NULL) {
	fn <- switch(estimator, fetwfe = fetwfe, etwfe = etwfe, betwfe = betwfe)
	args <- list(
		pdata = pdata,
		time_var = "year",
		unit_var = "unit",
		treatment = "treat",
		response = "y",
		verbose = FALSE
	)
	if (!is.null(indep_counts)) {
		args$indep_counts <- indep_counts
	}
	do.call(fn, args)
}

for (est in c("fetwfe", "etwfe", "betwfe")) {
	test_that(
		paste0(
			"indep_counts + late adoption: accessors succeed and labels match (",
			est,
			")"
		),
		{
			skip_if_not_installed("lme4")
			panel <- .make_late_adoption_panel()
			fit_no <- suppressWarnings(.fit_estimator(est, panel$pdata))
			fit_ic <- suppressWarnings(
				.fit_estimator(est, panel$pdata, panel$indep_counts)
			)

			# These succeed if either name propagation or the catt_df fallback
			# holds; the name/first_inds checks below isolate name propagation.
			expect_no_error(eventStudy(fit_ic))
			expect_no_error(cohortTimeATTs(fit_ic))
			expect_no_error(simultaneousCIs(fit_ic))

			expect_identical(
				names(fit_ic$cohort_probs),
				names(fit_no$cohort_probs)
			)
			expect_identical(names(fit_ic$cohort_probs), c("6", "7", "8", "9"))
			fi_no <- .resolve_cohort_offsets_and_first_inds(
				fit_no,
				fit_no$G,
				fit_no$T
			)$first_inds
			fi_ic <- .resolve_cohort_offsets_and_first_inds(
				fit_ic,
				fit_ic$G,
				fit_ic$T
			)$first_inds
			expect_identical(as.integer(fi_ic), as.integer(fi_no))
			expect_identical(as.integer(fi_ic), c(1L, 7L, 12L, 16L))

			# Same cohort proportions -> estimates match.
			expect_equal(fit_ic$att_hat, fit_no$att_hat)
			expect_equal(
				eventStudy(fit_ic)$estimate,
				eventStudy(fit_no)$estimate
			)
			expect_equal(
				cohortTimeATTs(fit_ic)$estimate,
				cohortTimeATTs(fit_no)$estimate
			)
		}
	)
}

test_that("legacy indep fit with unnamed cohort_probs is rescued via catt_df", {
	skip_if_not_installed("lme4")
	panel <- .make_late_adoption_panel()
	legacy <- .fit_estimator("fetwfe", panel$pdata, panel$indep_counts)
	names(legacy$cohort_probs) <- NULL
	names(legacy$cohort_probs_overall) <- NULL

	off <- .derive_cohort_offsets_from_fit(legacy)
	expect_identical(as.integer(off), c(6L, 7L, 8L, 9L))
	expect_identical(
		as.integer(
			.resolve_cohort_offsets_and_first_inds(
				legacy,
				legacy$G,
				legacy$T
			)$first_inds
		),
		c(1L, 7L, 12L, 16L)
	)
	expect_no_error(eventStudy(legacy))
	expect_no_error(cohortTimeATTs(legacy))
	expect_no_error(simultaneousCIs(legacy))
})

test_that("indep_counts re-weights eventStudy / att_hat but not cohortTimeATTs cells", {
	skip_if_not_installed("lme4")
	panel <- .make_late_adoption_panel()
	fit_no <- .fit_estimator("fetwfe", panel$pdata)
	# Skewed treated weights (same total N and never-treated count).
	ic_skew <- c(22L, 12L, 3L, 6L, 9L)
	stopifnot(sum(ic_skew) == sum(panel$indep_counts))
	fit_sk <- .fit_estimator("fetwfe", panel$pdata, ic_skew)

	expect_no_error(eventStudy(fit_sk))
	expect_equal(
		cohortTimeATTs(fit_sk)$estimate,
		cohortTimeATTs(fit_no)$estimate
	)
	expect_false(isTRUE(all.equal(fit_sk$att_hat, fit_no$att_hat)))
	expect_false(isTRUE(all.equal(
		eventStudy(fit_sk)$estimate,
		eventStudy(fit_no)$estimate
	)))
})
