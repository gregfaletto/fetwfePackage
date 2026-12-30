# Shared S3 helpers in R/class_helpers.R: independent per-class max_cohorts
# options across print methods, and required max_cohorts on .truncate_catt().

# Descending cohort labels so order_by = "cohort" reorders them ascending.
.make_catt_df_5 <- function() {
	out <- data.frame(
		cohort = paste0("c", 5:1),
		estimate = seq(0.1, 0.5, length.out = 5),
		se = rep(0.05, 5),
		ci_low = seq(0.0, 0.4, length.out = 5),
		ci_high = seq(0.2, 0.6, length.out = 5),
		p_value = rep(0.01, 5),
		stringsAsFactors = FALSE
	)
	class(out) <- c("catt_df", "data.frame")
	out
}

# Real fit with G = 5 so eventStudy()'s validator passes with the 5-row stub.
.make_minimal_obj <- function(klass) {
	set.seed(2026)
	coefs <- genCoefs(G = 5, T = 7, d = 0, density = 0.5, eff_size = 1)
	# Continue the ambient RNG set above.
	sim <- simulateData(
		coefs,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	obj <- switch(
		klass,
		fetwfe = suppressWarnings(fetwfeWithSimulatedData(sim, q = 0.5)),
		etwfe = etwfeWithSimulatedData(sim),
		betwfe = suppressWarnings(betwfeWithSimulatedData(sim, q = 0.5)),
		stop("Unknown klass: ", klass)
	)
	obj$catt_df <- .make_catt_df_5()
	obj
}

test_that("per-class max_cohorts options are independent across print methods", {
	prev <- options(
		fetwfe.max_cohorts = 1,
		etwfe.max_cohorts = 2,
		betwfe.max_cohorts = 3
	)
	on.exit(options(prev), add = TRUE)

	out_fetwfe <- paste(
		capture.output(print(.make_minimal_obj("fetwfe"))),
		collapse = "\n"
	)
	out_etwfe <- paste(
		capture.output(print(.make_minimal_obj("etwfe"))),
		collapse = "\n"
	)
	out_betwfe <- paste(
		capture.output(print(.make_minimal_obj("betwfe"))),
		collapse = "\n"
	)

	expect_match(out_fetwfe, "and 4 more cohorts", fixed = TRUE)
	expect_match(out_etwfe, "and 3 more cohorts", fixed = TRUE)
	expect_match(out_betwfe, "and 2 more cohorts", fixed = TRUE)
})

test_that(".truncate_catt requires max_cohorts (no default)", {
	expect_error(
		fetwfe:::.truncate_catt(.make_catt_df_5()),
		'argument "max_cohorts" is missing'
	)
})
