# cohortTimeATTs() and tidy.cohortTimeATTs(): shape, per-cell SE cross-check
# against simultaneousCIs(family = "all_post_treatment"), fusion/NA rules, tidy.

.cta_coefs <- genCoefs(
	G = 4,
	T = 6,
	d = 2,
	density = 0.5,
	eff_size = 2,
	seed = 101
)
.cta_dat <- simulateData(
	.cta_coefs,
	N = 160,
	sig_eps_sq = 1,
	sig_eps_c_sq = 0.5,
	seed = 101
)
.cta_fits <- list(
	fetwfe = fetwfeWithSimulatedData(.cta_dat, lambda_selection = "bic"),
	etwfe = etwfeWithSimulatedData(.cta_dat),
	betwfe = betwfeWithSimulatedData(.cta_dat, lambda_selection = "bic")
)

# Low-density fit that partially fuses cells to zero.
.cta_fused_fit <- fetwfeWithSimulatedData(
	simulateData(
		genCoefs(G = 4, T = 6, d = 2, density = 0.2, eff_size = 2, seed = 101),
		N = 160,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 101
	)
)

test_that("cohortTimeATTs shape, class, and columns per estimator", {
	for (nm in names(.cta_fits)) {
		res <- .cta_fits[[nm]]
		cta <- cohortTimeATTs(res)
		num_treats <- length(res$treat_inds)

		expect_s3_class(cta, "cohortTimeATTs")
		expect_identical(class(cta), c("cohortTimeATTs", "data.frame"))
		expect_equal(nrow(cta), num_treats)

		base_cols <- c(
			"cohort",
			"time",
			"estimate",
			"se",
			"ci_low",
			"ci_high",
			"p_value"
		)
		has_sel <- nm %in% c("fetwfe", "betwfe")
		expect_identical(
			names(cta),
			if (has_sel) c(base_cols, "selected") else base_cols
		)
		expect_type(cta$cohort, "character")
		expect_true(is.numeric(cta$time))
	}
})

test_that("cohortTimeATTs estimates equal beta_hat[treat_inds]", {
	for (nm in names(.cta_fits)) {
		res <- .cta_fits[[nm]]
		cta <- cohortTimeATTs(res)
		expect_equal(cta$estimate, unname(res$beta_hat[res$treat_inds]))
	}
})

test_that("time labels match cohort adoption time + event time", {
	for (nm in names(.cta_fits)) {
		res <- .cta_fits[[nm]]
		cta <- cohortTimeATTs(res)
		for (lab in unique(cta$cohort)) {
			tt <- cta$time[cta$cohort == lab]
			expect_equal(tt[1], as.numeric(lab))
			if (length(tt) > 1L) {
				expect_equal(diff(tt), rep(1, length(tt) - 1L))
			}
		}
	}
})

test_that("per-cell SE matches simultaneousCIs(all_post_treatment)", {
	skip_on_cran()
	for (nm in names(.cta_fits)) {
		res <- .cta_fits[[nm]]
		cta <- cohortTimeATTs(res)
		sci <- simultaneousCIs(
			res,
			family = "all_post_treatment",
			alpha = res$alpha
		)
		expect_equal(sci$ci$estimate, cta$estimate)
		pc <- sci$pointwise_critical_value
		se_ref <- (sci$ci$pointwise_ci_high - sci$ci$pointwise_ci_low) /
			(2 * pc)
		expect_true(all(is.finite(cta$se)))
		expect_equal(length(se_ref), length(cta$se))
		expect_lt(max(abs(cta$se - se_ref)), 1e-8)
	}
})

test_that("cluster se_type per-cell SE matches simultaneousCIs", {
	skip_on_cran()
	cluster_fits <- list(
		fetwfe = fetwfeWithSimulatedData(.cta_dat, se_type = "cluster"),
		etwfe = etwfeWithSimulatedData(.cta_dat, se_type = "cluster")
	)
	for (nm in names(cluster_fits)) {
		res <- cluster_fits[[nm]]
		expect_identical(res$se_type, "cluster")
		cta <- cohortTimeATTs(res)
		sci <- simultaneousCIs(
			res,
			family = "all_post_treatment",
			alpha = res$alpha
		)
		expect_equal(sci$ci$estimate, cta$estimate)
		pc <- sci$pointwise_critical_value
		se_ref <- (sci$ci$pointwise_ci_high - sci$ci$pointwise_ci_low) /
			(2 * pc)
		expect_true(all(is.finite(cta$se)))
		expect_lt(max(abs(cta$se - se_ref)), 1e-8)
	}
})

test_that("cell estimates aggregate to the per-cohort cohortStudy estimates", {
	for (nm in names(.cta_fits)) {
		res <- .cta_fits[[nm]]
		cta <- cohortTimeATTs(res)
		cs <- cohortStudy(res)
		for (g in seq_len(res$G)) {
			cells_g <- cta$estimate[cta$cohort == cs$cohort[g]]
			expect_equal(mean(cells_g), cs$estimate[g])
		}
	}
})

test_that("CI bounds are pointwise Wald and respond to alpha", {
	res <- .cta_fits$etwfe
	a <- 0.05
	cta <- cohortTimeATTs(res, alpha = a)
	z <- stats::qnorm(1 - a / 2)
	expect_equal(cta$ci_low, cta$estimate - z * cta$se)
	expect_equal(cta$ci_high, cta$estimate + z * cta$se)
	cta_wide <- cohortTimeATTs(res, alpha = 0.20)
	w05 <- cta$ci_high - cta$ci_low
	w20 <- cta_wide$ci_high - cta_wide$ci_low
	expect_true(all(w20 < w05))
})

test_that("fused-away cells follow the zero/NA convention", {
	cta <- cohortTimeATTs(.cta_fused_fit)
	fused <- cta$se == 0
	expect_gt(sum(fused), 0) # fixture genuinely fuses cells
	expect_true(all(cta$estimate[fused] == 0))
	expect_true(all(cta$ci_low[fused] == 0))
	expect_true(all(cta$ci_high[fused] == 0))
	expect_true(all(is.na(cta$p_value[fused])))
	expect_true(all(!cta$selected[fused]))
	expect_true(all(cta$se[!fused] > 0))
	expect_true(all(is.finite(cta$p_value[!fused])))
	expect_true(all(cta$selected[!fused]))
})

test_that("selected column equals (estimate != 0) for bridge estimators", {
	for (nm in c("fetwfe", "betwfe")) {
		cta <- cohortTimeATTs(.cta_fits[[nm]])
		expect_identical(cta$selected, cta$estimate != 0)
	}
})

test_that("no-SE fit (q >= 1) yields all-NA SE/CI/p but keeps estimates", {
	res_q1 <- fetwfeWithSimulatedData(
		.cta_dat,
		q = 1,
		lambda_selection = "bic"
	)
	expect_false(isTRUE(res_q1$internal$calc_ses))
	cta <- cohortTimeATTs(res_q1)
	expect_equal(cta$estimate, unname(res_q1$beta_hat[res_q1$treat_inds]))
	expect_true(all(is.na(cta$se)))
	expect_true(all(is.na(cta$ci_low)))
	expect_true(all(is.na(cta$ci_high)))
	expect_true(all(is.na(cta$p_value)))
})

test_that("fully fused fit (no cells selected) yields all-NA SEs", {
	# Empty support -> calc_ses = FALSE -> NA SEs (distinct from partial-fusion 0).
	all_fused <- fetwfeWithSimulatedData(
		simulateData(
			genCoefs(
				G = 4,
				T = 6,
				d = 2,
				density = 0.05,
				eff_size = 2,
				seed = 1
			),
			N = 160,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 1
		),
		lambda_selection = "bic"
	)
	expect_false(isTRUE(all_fused$att_selected)) # fixture genuinely fuses all
	cta <- cohortTimeATTs(all_fused)
	expect_true(all(cta$estimate == 0))
	expect_true(all(is.na(cta$se)))
	expect_true(all(is.na(cta$ci_low)))
	expect_true(all(is.na(cta$ci_high)))
	expect_true(all(is.na(cta$p_value)))
	expect_true(all(!cta$selected))
})

test_that("tidy.cohortTimeATTs renames columns and computes statistic", {
	skip_if_not_installed("broom")
	cta <- cohortTimeATTs(.cta_fits$fetwfe)
	td <- broom::tidy(cta)

	expect_equal(nrow(td), nrow(cta))
	expect_true(all(
		c(
			"term",
			"time",
			"estimate",
			"std.error",
			"statistic",
			"p.value",
			"conf.low",
			"conf.high",
			"selected"
		) %in%
			names(td)
	))
	expect_match(td$term[1], "^cohort_.*_time_.*$")
	expect_equal(td$term, paste0("cohort_", cta$cohort, "_time_", cta$time))
	expect_equal(td$std.error, cta$se)
	expect_equal(td$conf.low, cta$ci_low)
	expect_equal(td$conf.high, cta$ci_high)
	expect_equal(td$time, cta$time)
	expect_equal(
		td$statistic,
		ifelse(cta$se > 0, cta$estimate / cta$se, NA_real_)
	)

	td_e <- broom::tidy(cohortTimeATTs(.cta_fits$etwfe))
	expect_false("selected" %in% names(td_e))
})

test_that("tidy.cohortTimeATTs guards against a mutated frame", {
	skip_if_not_installed("broom")
	cta <- cohortTimeATTs(.cta_fits$etwfe)
	bad <- cta
	bad$time <- NULL
	expect_error(
		broom::tidy(bad),
		"tidy.cohortTimeATTs(): input is missing required columns: time. If you have mutated the `cohortTimeATTs` object",
		fixed = TRUE
	)
})

test_that("tidy.cohortTimeATTs respects conf.int = FALSE and preserves column order", {
	cta_fet <- cohortTimeATTs(.cta_fits$fetwfe)
	td_fet_full <- generics::tidy(cta_fet, conf.int = TRUE)
	td_fet_no_ci <- generics::tidy(cta_fet, conf.int = FALSE)
	expect_identical(class(td_fet_no_ci), "data.frame")
	expect_named(
		td_fet_no_ci,
		c(
			"term",
			"time",
			"estimate",
			"std.error",
			"statistic",
			"p.value",
			"selected"
		)
	)
	expect_equal(td_fet_no_ci, td_fet_full[names(td_fet_no_ci)])

	cta_et <- cohortTimeATTs(.cta_fits$etwfe)
	td_et_full <- generics::tidy(cta_et, conf.int = TRUE)
	td_et_no_ci <- generics::tidy(cta_et, conf.int = FALSE)
	expect_identical(class(td_et_no_ci), "data.frame")
	expect_named(
		td_et_no_ci,
		c("term", "time", "estimate", "std.error", "statistic", "p.value")
	)
	expect_equal(td_et_no_ci, td_et_full[names(td_et_no_ci)])
})

test_that("tidy.cohortTimeATTs validates conf.int", {
	cta <- cohortTimeATTs(.cta_fits$fetwfe)
	for (bad in list(NA, "yes", c(TRUE, FALSE), 1)) {
		expect_error(
			generics::tidy(cta, conf.int = bad),
			"`conf.int`",
			fixed = TRUE
		)
	}
})

test_that("tidy.cohortTimeATTs handles zero-row inputs", {
	for (est in c("fetwfe", "etwfe")) {
		cta0 <- cohortTimeATTs(.cta_fits[[est]])[0, , drop = FALSE]
		for (ci in c(TRUE, FALSE)) {
			td0 <- generics::tidy(cta0, conf.int = ci)
			expected_cols <- c(
				"term",
				"time",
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

test_that("twfeCovs and non-estimator inputs are rejected helpfully", {
	tc <- twfeCovsWithSimulatedData(.cta_dat)
	expect_error(cohortTimeATTs(tc), "twfeCovs")
	expect_error(cohortTimeATTs(tc), "cohortStudy")

	expect_error(cohortTimeATTs(list(a = 1)), "requires a fitted object")
	expect_error(
		cohortTimeATTs(.cta_fits$etwfe, alpha = 1.5),
		"alpha"
	)
})
