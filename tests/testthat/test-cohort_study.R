# Tests for cohortStudy() and tidy.cohortStudy().

library(testthat)
library(fetwfe)

# Shared panel fixture across all four estimators.
.cs_setup <- function(seed = 20260525) {
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = seed
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
	list(coefs = coefs, sim = sim)
}

.cs_fit_cache <- new.env(parent = emptyenv())
.cs_fit <- function(est) {
	if (!exists(est, envir = .cs_fit_cache, inherits = FALSE)) {
		sim <- .cs_setup()$sim
		fit <- switch(
			est,
			fetwfe = fetwfeWithSimulatedData(sim, lambda_selection = "bic"),
			etwfe = etwfeWithSimulatedData(sim),
			betwfe = betwfeWithSimulatedData(sim, lambda_selection = "bic"),
			twfeCovs = suppressWarnings(twfeCovsWithSimulatedData(sim))
		)
		assign(est, fit, envir = .cs_fit_cache)
	}
	get(est, envir = .cs_fit_cache, inherits = FALSE)
}

test_that("cohortStudy returns class c('cohortStudy', 'catt_df', 'data.frame')", {
	for (est in c("fetwfe", "etwfe", "betwfe")) {
		res <- .cs_fit(est)
		cs <- cohortStudy(res)
		expect_s3_class(cs, "cohortStudy")
		expect_s3_class(cs, "catt_df")
		expect_s3_class(cs, "data.frame")
		expect_identical(
			class(cs),
			c("cohortStudy", "catt_df", "data.frame")
		)
	}
})

test_that("cohortStudy column shape: fetwfe and betwfe include `selected`", {
	res_f <- .cs_fit("fetwfe")
	cs_f <- cohortStudy(res_f)
	expect_named(
		cs_f,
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

	res_b <- .cs_fit("betwfe")
	cs_b <- cohortStudy(res_b)
	expect_named(
		cs_b,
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

test_that("cohortStudy column shape: etwfe has no `selected`", {
	res_e <- .cs_fit("etwfe")
	cs_e <- cohortStudy(res_e)
	expect_named(
		cs_e,
		c("cohort", "estimate", "se", "ci_low", "ci_high", "p_value")
	)
})

test_that("cohortStudy preserves content of result$catt_df", {
	for (est in c("fetwfe", "etwfe", "betwfe")) {
		res <- .cs_fit(est)
		cs <- cohortStudy(res)
		expect_equal(nrow(cs), nrow(res$catt_df))
		expect_equal(names(cs), names(res$catt_df))
		expect_equal(unclass(cs), unclass(res$catt_df))
	}
})

test_that("cohortStudy column types are well-formed", {
	res <- .cs_fit("fetwfe")
	expect_true(res$calc_ses)
	cs <- cohortStudy(res)
	expect_true(is.character(cs$cohort) || is.numeric(cs$cohort))
	expect_false(anyNA(suppressWarnings(as.numeric(cs$cohort))))
	expect_true(is.numeric(cs$estimate))
	expect_true(is.numeric(cs$se))
	expect_true(is.numeric(cs$ci_low))
	expect_true(is.numeric(cs$ci_high))
	expect_true(is.numeric(cs$p_value))
	expect_true(is.logical(cs$selected))
})

test_that("zeroed-out cohorts carry se 0 on a fit with SEs; on a fit without SEs every se is NA, theirs included (#516)", {
	setup <- .cs_setup(seed = 2026)
	fits <- list(
		fetwfe = fetwfeWithSimulatedData(setup$sim, lambda_selection = "bic"),
		betwfe = betwfeWithSimulatedData(setup$sim, lambda_selection = "bic")
	)
	for (est in names(fits)) {
		cs <- cohortStudy(fits[[est]])
		zeroed <- !cs$selected
		expect_true(any(zeroed), info = est)
		expect_equal(cs$se[zeroed], rep(0, sum(zeroed)), info = est)
		expect_equal(cs$ci_low[zeroed], rep(0, sum(zeroed)), info = est)
		expect_equal(cs$ci_high[zeroed], rep(0, sum(zeroed)), info = est)
		expect_true(all(is.na(cs$p_value[zeroed])), info = est)

		cta <- cohortTimeATTs(fits[[est]])
		zeroed_cells <- !cta$selected
		expect_true(any(zeroed_cells), info = est)
		expect_equal(
			cta$se[zeroed_cells],
			rep(0, sum(zeroed_cells)),
			info = est
		)
		expect_equal(
			cta$ci_low[zeroed_cells],
			rep(0, sum(zeroed_cells)),
			info = est
		)
		expect_equal(
			cta$ci_high[zeroed_cells],
			rep(0, sum(zeroed_cells)),
			info = est
		)
		expect_true(all(is.na(cta$p_value[zeroed_cells])), info = est)
	}

	fit_no_se <- fetwfe(
		pdata = setup$sim$pdata,
		time_var = setup$sim$time_var,
		unit_var = setup$sim$unit_var,
		treatment = setup$sim$treatment,
		response = setup$sim$response,
		covs = setup$sim$covs,
		gls = FALSE,
		lambda_selection = "bic"
	)
	expect_false(fit_no_se$calc_ses)
	cs_no_se <- cohortStudy(fit_no_se)
	expect_true(any(!cs_no_se$selected))
	expect_identical(cs_no_se[["se"]], rep(NA_real_, nrow(fit_no_se$catt_df)))
	expect_identical(
		unlist(cs_no_se[c("ci_low", "ci_high")], use.names = FALSE),
		rep(NA_real_, 2L * nrow(fit_no_se$catt_df))
	)
	expect_identical(
		generics::tidy(fit_no_se)$std.error,
		rep(NA_real_, nrow(fit_no_se$catt_df) + 1L)
	)
	expect_identical(
		generics::tidy(cs_no_se)$std.error,
		rep(NA_real_, nrow(fit_no_se$catt_df))
	)
	expect_true(any(cohortTimeATTs(fit_no_se)$estimate != 0))
	expect_identical(
		cohortTimeATTs(fit_no_se)$se,
		rep(NA_real_, length(fit_no_se$treat_inds))
	)
	expect_identical(
		unlist(
			cohortTimeATTs(fit_no_se)[c("ci_low", "ci_high")],
			use.names = FALSE
		),
		rep(NA_real_, 2L * length(fit_no_se$treat_inds))
	)

	skip_if_not_installed("broom")
	for (est in names(fits)) {
		n_zeroed <- sum(!cohortStudy(fits[[est]])$selected)

		td_fit <- broom::tidy(fits[[est]])
		rows_fit <- td_fit$term != "ATT" & !td_fit$selected
		expect_equal(sum(rows_fit), n_zeroed, info = est)
		expect_equal(td_fit$std.error[rows_fit], rep(0, n_zeroed), info = est)
		expect_true(all(is.na(td_fit$statistic[rows_fit])), info = est)
		expect_true(all(is.na(td_fit$p.value[rows_fit])), info = est)

		td_cs <- broom::tidy(cohortStudy(fits[[est]]))
		rows_cs <- !td_cs$selected
		expect_equal(sum(rows_cs), n_zeroed, info = est)
		expect_equal(td_cs$std.error[rows_cs], rep(0, n_zeroed), info = est)
		expect_true(all(is.na(td_cs$statistic[rows_cs])), info = est)
		expect_true(all(is.na(td_cs$p.value[rows_cs])), info = est)
	}
})

test_that("tidy.cohortStudy produces broom-shape output (fetwfe with selected)", {
	skip_if_not_installed("broom")
	res <- .cs_fit("fetwfe")
	cs <- cohortStudy(res)
	td <- broom::tidy(cs)
	expect_s3_class(td, "data.frame")
	expect_named(
		td,
		c(
			"term",
			"estimate",
			"std.error",
			"statistic",
			"p.value",
			"conf.low",
			"conf.high",
			"selected"
		)
	)
	expect_equal(nrow(td), nrow(cs))
	expect_equal(td$term, paste0("cohort_", cs$cohort))
	expect_equal(td$estimate, cs$estimate)
	expect_equal(td$std.error, cs$se)
	expect_equal(td$conf.low, cs$ci_low)
	expect_equal(td$conf.high, cs$ci_high)
	expect_equal(td$p.value, cs$p_value)
	for (i in seq_len(nrow(td))) {
		if (is.na(cs$se[i]) || cs$se[i] == 0) {
			expect_true(is.na(td$statistic[i]))
		} else {
			expect_equal(td$statistic[i], cs$estimate[i] / cs$se[i])
		}
	}
})

test_that("tidy.cohortStudy omits `selected` for etwfe (no selection step)", {
	skip_if_not_installed("broom")
	res <- .cs_fit("etwfe")
	cs <- cohortStudy(res)
	td <- broom::tidy(cs)
	expect_false("selected" %in% names(td))
	expect_named(
		td,
		c(
			"term",
			"estimate",
			"std.error",
			"statistic",
			"p.value",
			"conf.low",
			"conf.high"
		)
	)
})

test_that("tidy.cohortStudy is registered and dispatches via broom::tidy", {
	skip_if_not_installed("broom")
	res <- .cs_fit("fetwfe")
	expect_false(
		is.null(getS3method("tidy", "cohortStudy", optional = TRUE))
	)
	cs <- cohortStudy(res)
	expect_s3_class(broom::tidy(cs), "data.frame")
})

test_that("cohortStudy()$Cohort (old name) fires the migration error", {
	res <- .cs_fit("fetwfe")
	cs <- cohortStudy(res)
	expect_error(
		cs[["Cohort"]],
		"`Cohort` was renamed to `cohort` in fetwfe 1.11.0",
		fixed = TRUE
	)
	expect_error(
		cs[["Estimated TE"]],
		"`Estimated TE` was renamed to `estimate` in fetwfe 1.11.0",
		fixed = TRUE
	)
	expect_error(
		cs$SE,
		"`SE` was renamed to `se` in fetwfe 1.11.0",
		fixed = TRUE
	)
	expect_error(
		cs[, "P_value"],
		"`P_value` was renamed to `p_value` in fetwfe 1.11.0",
		fixed = TRUE
	)
})

test_that("cohortStudy()$cohort (new name) works without firing the migration error", {
	res <- .cs_fit("fetwfe")
	cs <- cohortStudy(res)
	expect_equal(cs$cohort, res$catt_df$cohort)
	expect_equal(cs[["estimate"]], res$catt_df$estimate)
})

test_that("cohortStudy() errors on non-fitted-class input", {
	expect_error(
		cohortStudy(list(foo = 1)),
		"fetwfe.*etwfe.*betwfe.*twfeCovs"
	)
	expect_error(
		cohortStudy("not a fit"),
		"fetwfe.*etwfe.*betwfe.*twfeCovs"
	)
	expect_error(
		cohortStudy(data.frame(x = 1)),
		"fetwfe.*etwfe.*betwfe.*twfeCovs"
	)
	expect_error(
		cohortStudy(NULL),
		"fetwfe.*etwfe.*betwfe.*twfeCovs"
	)
})

test_that("cohortStudy() errors when catt_df slot is missing", {
	fake <- list(att_hat = 0)
	class(fake) <- "fetwfe"
	expect_error(
		cohortStudy(fake),
		"no `catt_df` slot",
		fixed = TRUE
	)

	res <- .cs_fit("fetwfe")
	res$catt_df <- NULL
	expect_error(
		cohortStudy(res),
		"no `catt_df` slot",
		fixed = TRUE
	)
})

test_that("cohortStudy works on a twfeCovs fit", {
	res_t <- .cs_fit("twfeCovs")
	cs_t <- cohortStudy(res_t)
	expect_s3_class(cs_t, "cohortStudy")
	expect_s3_class(cs_t, "catt_df")
	expect_s3_class(cs_t, "data.frame")
	expect_named(
		cs_t,
		c("cohort", "estimate", "se", "ci_low", "ci_high", "p_value")
	)
	expect_equal(nrow(cs_t), res_t$R)
})

test_that("standard data.frame operations work on cohortStudy output", {
	res <- .cs_fit("fetwfe")
	cs <- cohortStudy(res)
	expect_equal(nrow(cs), 3L)
	expect_equal(ncol(cs), 7L)
	expect_equal(dim(cs), c(3L, 7L))
	expect_s3_class(head(cs, 2L), "data.frame")
	expect_equal(nrow(head(cs, 2L)), 2L)
	sub <- cs[cs$selected, ]
	expect_s3_class(sub, "data.frame")
	expect_true(nrow(sub) <= nrow(cs))
})

test_that("cohortStudy() rejects a non-data.frame catt_df slot", {
	res <- .cs_fit("fetwfe")
	res$catt_df <- list(estimate = 1, se = 0.1)
	expect_error(
		cohortStudy(res),
		"`catt_df` slot is not a data.frame"
	)
	res$catt_df <- c(1, 2, 3)
	expect_error(
		cohortStudy(res),
		"`catt_df` slot is not a data.frame"
	)
})

test_that("tidy.cohortStudy() localizes error when required columns are missing", {
	skip_if_not_installed("broom")
	res <- .cs_fit("fetwfe")
	cs <- cohortStudy(res)
	cs_broken <- cs
	cs_broken$ci_low <- NULL
	expect_error(
		broom::tidy(cs_broken),
		"tidy.cohortStudy(): input is missing required columns: ci_low. If you have mutated the `catt_df` slot",
		fixed = TRUE
	)
	cs_broken2 <- cs
	cs_broken2$ci_low <- NULL
	cs_broken2$ci_high <- NULL
	expect_error(
		broom::tidy(cs_broken2),
		"missing required columns: ci_low, ci_high"
	)
})

test_that("tidy.cohortStudy() respects conf.int = FALSE and preserves column order", {
	cs_fet <- cohortStudy(.cs_fit("fetwfe"))
	td_fet_full <- generics::tidy(cs_fet, conf.int = TRUE)
	td_fet_no_ci <- generics::tidy(cs_fet, conf.int = FALSE)
	expect_identical(class(td_fet_no_ci), "data.frame")
	expect_named(
		td_fet_no_ci,
		c("term", "estimate", "std.error", "statistic", "p.value", "selected")
	)
	expect_equal(td_fet_no_ci, td_fet_full[names(td_fet_no_ci)])

	cs_et <- cohortStudy(.cs_fit("etwfe"))
	td_et_full <- generics::tidy(cs_et, conf.int = TRUE)
	td_et_no_ci <- generics::tidy(cs_et, conf.int = FALSE)
	expect_identical(class(td_et_no_ci), "data.frame")
	expect_named(
		td_et_no_ci,
		c("term", "estimate", "std.error", "statistic", "p.value")
	)
	expect_equal(td_et_no_ci, td_et_full[names(td_et_no_ci)])
})

test_that("tidy.cohortStudy() validates conf.int", {
	cs <- cohortStudy(.cs_fit("fetwfe"))
	for (bad in list(NA, "yes", c(TRUE, FALSE), 1)) {
		expect_error(
			generics::tidy(cs, conf.int = bad),
			"`conf.int`",
			fixed = TRUE
		)
	}
})

test_that("tidy.cohortStudy() handles zero-row inputs", {
	for (est in c("fetwfe", "etwfe")) {
		cs0 <- cohortStudy(.cs_fit(est))[0, , drop = FALSE]
		for (ci in c(TRUE, FALSE)) {
			td0 <- generics::tidy(cs0, conf.int = ci)
			expected_cols <- c(
				"term",
				"estimate",
				"std.error",
				"statistic",
				"p.value",
				if (ci) c("conf.low", "conf.high"),
				if (est == "fetwfe") "selected"
			)
			expect_identical(class(td0), "data.frame")
			expect_identical(nrow(td0), 0L)
			expect_named(td0, expected_cols)
			expect_identical(td0$term, character(0))
			expect_identical(td0$statistic, numeric(0))
		}
	}
})
