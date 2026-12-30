# Cross-accessor guardrail for `.recompute_gram_and_sandwich()`: pins
# cross-accessor estimate/SE agreement (Part 1), absolute SE snapshots (Part 2),
# and `calc_ses = FALSE` degradation (Part 3). `simultaneousCIs()` has no `se`
# column, so pointwise SE is recovered from the pointwise CI half-width.

.g400_dat <- local({
	cf <- genCoefs(G = 4, T = 6, d = 2, density = 0.5, eff_size = 2, seed = 101)
	simulateData(cf, N = 160, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 101)
})

# Six fixtures covering `fetwfe`, `etwfe`, and `betwfe` at `se_type = "default"`
# and `"cluster"` (partial-support, NA-sentinel, and cluster-sandwich paths).
.g400_fits <- list(
	"fetwfe/default" = fetwfeWithSimulatedData(
		.g400_dat,
		q = 0.5,
		lambda.min = 1e-3,
		se_type = "default",
		verbose = FALSE
	),
	"etwfe/default" = etwfeWithSimulatedData(
		.g400_dat,
		se_type = "default",
		verbose = FALSE
	),
	"betwfe/default" = betwfeWithSimulatedData(
		.g400_dat,
		lambda.min = 1e-3,
		se_type = "default",
		verbose = FALSE
	),
	"fetwfe/cluster" = fetwfeWithSimulatedData(
		.g400_dat,
		q = 0.5,
		lambda.min = 1e-3,
		se_type = "cluster",
		verbose = FALSE
	),
	"etwfe/cluster" = etwfeWithSimulatedData(
		.g400_dat,
		se_type = "cluster",
		verbose = FALSE
	),
	"betwfe/cluster" = betwfeWithSimulatedData(
		.g400_dat,
		lambda.min = 1e-3,
		se_type = "cluster",
		verbose = FALSE
	)
)

# q = 1 gives `calc_ses = FALSE` (SE-unavailable path).
.g400_fit_q1 <- fetwfeWithSimulatedData(.g400_dat, q = 1, verbose = FALSE)

.g400_se_of_sci <- function(sci) {
	(sci$ci$pointwise_ci_high - sci$ci$estimate) / sci$pointwise_critical_value
}

# --- Part 1: cross-accessor equality -----------------------------------------
# Catches divergence in accessor-level assembly outside the shared scaffold
# (Part 2's absolute pins guard `.recompute_gram_and_sandwich()` itself, plus
# `simultaneousCIs()`'s own SE assembly).

.g400_expect_anchors <- function(fit, label) {
	a <- fit$alpha

	# Anchor A: cohortTimeATTs <-> all_post_treatment (identical `tes[idx]`).
	cta <- cohortTimeATTs(fit)
	ap <- simultaneousCIs(fit, family = "all_post_treatment", alpha = a)
	expect_equal(
		cta$estimate,
		ap$ci$estimate,
		tolerance = 1e-12,
		info = paste(label, "Anchor A estimate")
	)
	expect_lt(max(abs(cta$se - .g400_se_of_sci(ap))), 1e-12)

	# Anchor B: eventStudy <-> event_study (finite rows only).
	es <- eventStudy(fit)
	esr <- simultaneousCIs(fit, family = "event_study", alpha = a)
	fin <- is.finite(es$se)
	expect_true(any(fin), info = paste(label, "has a finite event-time SE"))
	expect_equal(
		es$estimate[fin],
		esr$ci$estimate[fin],
		tolerance = 1e-12,
		info = paste(label, "Anchor B estimate")
	)
	expect_lt(max(abs(es$se[fin] - .g400_se_of_sci(esr)[fin])), 1e-12)

	# Anchor C: cohortStudy <-> cohort.
	cs <- cohortStudy(fit)
	co <- simultaneousCIs(fit, family = "cohort", alpha = a)
	expect_equal(
		cs$estimate,
		co$ci$estimate,
		tolerance = 1e-9,
		info = paste(label, "Anchor C estimate")
	)
	expect_lt(max(abs(cs$se - .g400_se_of_sci(co))), 1e-12)
}

test_that("cross-accessor routing anchors: accessors agree, but are blind to changes inside the shared scaffold (#400/#429)", {
	for (label in names(.g400_fits)) {
		.g400_expect_anchors(.g400_fits[[label]], label)
	}
})

# --- Part 2: absolute SE snapshots ------------------------------------------

test_that("scaffold SEs match pinned pre-refactor values on the fetwfe/default fixture (#400 guardrail)", {
	fit <- .g400_fits[["fetwfe/default"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.1442995, 0.2002907, 0.2344285, 0.2254191, 0.1723328),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.1723328, 0.1421971, 0.1514706, 0.1387407),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.1723328,
			0.1723328,
			0.1723328,
			0.1723328,
			0.1723328,
			0.1333289,
			0.1800408,
			0.1800408,
			0.2360628,
			0.1333289,
			0.1968222,
			0.1968222,
			0.1333289,
			0.2149182
		),
		tolerance = 1e-6
	)
	# Pin `simultaneousCIs()`'s own SE assembly separately as an absolute literal
	# (do not replace with `cohortStudy(fit)$se`, which collapses back to parity).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.1723328, 0.1421971, 0.1514706, 0.1387407),
		tolerance = 1e-6
	)
})

test_that("scaffold SEs match pinned pre-refactor values on the fetwfe/cluster fixture (#400 guardrail)", {
	fit <- .g400_fits[["fetwfe/cluster"]]
	expect_equal(
		cohortStudy(fit)$se,
		c(0.1864870, 0.1211533, 0.1397884, 0.1408400),
		tolerance = 1e-6
	)
	expect_equal(
		eventStudy(fit)$se,
		c(0.1487052, 0.1964933, 0.2315122, 0.2233892, 0.1864870),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.1864870,
			0.1864870,
			0.1864870,
			0.1864870,
			0.1864870,
			0.1382920,
			0.1709245,
			0.1709245,
			0.2283518,
			0.1382920,
			0.1834869,
			0.1834869,
			0.1382920,
			0.2233725
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.1864870, 0.1211533, 0.1397884, 0.1408400),
		tolerance = 1e-6
	)
})

# On both `betwfe` fixtures below, `cohortTimeATTs()$se[4]` is exact 0 because
# the bridge selects out that cell (13 of 14 cells selected).

test_that("scaffold SEs match pinned pre-refactor values on the etwfe/default fixture (#400 guardrail, #429)", {
	fit <- .g400_fits[["etwfe/default"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.1639891, 0.2085174, 0.2833031, 0.2903975, 0.3223087),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.2266507, 0.1954749, 0.1990295, 0.2088314),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2820758,
			0.2887492,
			0.2977382,
			0.3223087,
			0.3223087,
			0.2606832,
			0.2726312,
			0.3009939,
			0.3009939,
			0.2648504,
			0.2952462,
			0.2952462,
			0.2696002,
			0.2696002
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.2266507, 0.1954749, 0.1990295, 0.2088314),
		tolerance = 1e-6
	)
})

test_that("scaffold SEs match pinned pre-refactor values on the betwfe/default fixture (#400 guardrail, #429)", {
	fit <- .g400_fits[["betwfe/default"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.1591171, 0.2036064, 0.2569642, 0.3078841, 0.2826046),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.1490514, 0.1604112, 0.1738290, 0.1978270),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2515420,
			0.2568852,
			0.2661261,
			0.0000000,
			0.2826046,
			0.2407671,
			0.2529209,
			0.2566070,
			0.2715172,
			0.2542477,
			0.2581047,
			0.2749440,
			0.2484576,
			0.2666360
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.1490514, 0.1604112, 0.1738290, 0.1978270),
		tolerance = 1e-6
	)
})

test_that("scaffold SEs match pinned pre-refactor values on the etwfe/cluster fixture (#400 guardrail, #429)", {
	fit <- .g400_fits[["etwfe/cluster"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.1594857, 0.2023723, 0.2713419, 0.2610870, 0.3509609),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.2396085, 0.1776220, 0.1807051, 0.1994378),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2793386,
			0.3315840,
			0.2900008,
			0.2623502,
			0.3509609,
			0.2679904,
			0.2633195,
			0.2752361,
			0.2808612,
			0.2747036,
			0.2777359,
			0.2615971,
			0.2568748,
			0.2671456
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.2396085, 0.1776220, 0.1807051, 0.1994378),
		tolerance = 1e-6
	)
})

test_that("scaffold SEs match pinned pre-refactor values on the betwfe/cluster fixture (#400 guardrail, #429)", {
	fit <- .g400_fits[["betwfe/cluster"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.1569983, 0.1996929, 0.2494577, 0.3067445, 0.3083088),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.1648825, 0.1514423, 0.1534372, 0.2044426),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2422136,
			0.2893479,
			0.2629059,
			0.0000000,
			0.3083088,
			0.2450568,
			0.2540328,
			0.2599244,
			0.2661369,
			0.2542525,
			0.2623674,
			0.2549319,
			0.2640755,
			0.2708483
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.1648825, 0.1514423, 0.1534372, 0.2044426),
		tolerance = 1e-6
	)
})

# --- Part 3: SE-unavailable fits degrade consistently ---------------------------

test_that("an SE-unavailable fit degrades consistently: accessors -> NA, simultaneousCIs -> stop (#400 guardrail)", {
	fq <- .g400_fit_q1
	expect_false(isTRUE(fq$internal$calc_ses))

	es_se <- eventStudy(fq)$se
	expect_true(length(es_se) > 0 && all(is.na(es_se)))
	cta_se <- cohortTimeATTs(fq)$se
	expect_true(length(cta_se) > 0 && all(is.na(cta_se)))

	expect_error(simultaneousCIs(fq, family = "event_study"), "calc_ses")
	expect_error(simultaneousCIs(fq, family = "all_post_treatment"), "calc_ses")

	# Exercises `calc_ses = FALSE` from `q = 1`, not the singular-Gram branch
	# (see `.recompute_gram_and_sandwich()` in `R/variance_machinery.R`).
})
