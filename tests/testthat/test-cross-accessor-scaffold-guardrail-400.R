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

test_that("scaffold SEs match pinned values on the fetwfe/default fixture (#400 guardrail)", {
	fit <- .g400_fits[["fetwfe/default"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.2537490, 0.3857842, 0.6051202, 0.9990348, 0.2389562),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.2389562, 1.0705311, 0.4151614, 0.5278802),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2389562,
			0.2389562,
			0.2389562,
			0.2389562,
			0.2389562,
			0.3015334,
			0.8417226,
			1.4121874,
			1.9602716,
			0.3015334,
			0.4675674,
			0.7708131,
			0.3015334,
			0.8454243
		),
		tolerance = 1e-6
	)
	# Pin `simultaneousCIs()`'s own SE assembly separately as an absolute literal
	# (do not replace with `cohortStudy(fit)$se`, which collapses back to parity).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.2389562, 1.0705311, 0.4151614, 0.5278802),
		tolerance = 1e-6
	)
})

test_that("scaffold SEs match pinned values on the fetwfe/cluster fixture (#400 guardrail)", {
	fit <- .g400_fits[["fetwfe/cluster"]]
	expect_equal(
		cohortStudy(fit)$se,
		c(0.2506742, 1.0681965, 0.4109440, 0.5286452),
		tolerance = 1e-6
	)
	expect_equal(
		eventStudy(fit)$se,
		c(0.2563794, 0.3851956, 0.6035170, 0.9993339, 0.2506742),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2506742,
			0.2506742,
			0.2506742,
			0.2506742,
			0.2506742,
			0.3031053,
			0.8386273,
			1.4105582,
			1.9604939,
			0.3031053,
			0.4666210,
			0.7686979,
			0.3031053,
			0.8485391
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.2506742, 1.0681965, 0.4109440, 0.5286452),
		tolerance = 1e-6
	)
})

# On both `betwfe` fixtures below, `cohortTimeATTs()$se` is exact 0 for cells 4, 5
# and 11 because the bridge selects them out.

test_that("scaffold SEs match pinned values on the etwfe/default fixture (#400 guardrail, #429)", {
	fit <- .g400_fits[["etwfe/default"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.2729219, 0.3972515, 0.6441230, 1.0778193, 0.4042931),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.2903437, 1.1834400, 0.4510943, 0.7272779),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2999956,
			0.2921618,
			0.4608266,
			0.5137411,
			0.4042931,
			0.4708097,
			0.9106117,
			1.4730000,
			2.0712983,
			0.4364933,
			0.4921261,
			0.8070026,
			0.6633994,
			0.8700646
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.2903437, 1.1834400, 0.4510943, 0.7272779),
		tolerance = 1e-6
	)
})

test_that("scaffold SEs match pinned values on the betwfe/default fixture (#400 guardrail, #429)", {
	fit <- .g400_fits[["betwfe/default"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.2741696, 0.4030092, 0.5770264, 1.0026673, 0.0000000),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.1100518, 1.1164746, 0.2546841, 0.7797093),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2660567,
			0.2919948,
			0.3155686,
			0.0000000,
			0.0000000,
			0.4335459,
			0.8702766,
			1.4221467,
			1.9330642,
			0.4310783,
			0.0000000,
			0.6222008,
			0.6663930,
			0.9724330
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.1100518, 1.1164746, 0.2546841, 0.7797093),
		tolerance = 1e-6
	)
})

test_that("scaffold SEs match pinned values on the etwfe/cluster fixture (#400 guardrail, #429)", {
	fit <- .g400_fits[["etwfe/cluster"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.2702400, 0.3940607, 0.6389524, 1.0702945, 0.4274852),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.3005680, 1.1806225, 0.4433144, 0.7246365),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2974234,
			0.3345600,
			0.4558658,
			0.4784085,
			0.4274852,
			0.4748946,
			0.9078673,
			1.4679532,
			2.0684686,
			0.4425412,
			0.4818246,
			0.7953087,
			0.6583306,
			0.8693071
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.3005680, 1.1806225, 0.4433144, 0.7246365),
		tolerance = 1e-6
	)
})

test_that("scaffold SEs match pinned values on the betwfe/cluster fixture (#400 guardrail, #429)", {
	fit <- .g400_fits[["betwfe/cluster"]]
	expect_equal(
		eventStudy(fit)$se,
		c(0.2743683, 0.4025900, 0.5763172, 1.0050723, 0.0000000),
		tolerance = 1e-6
	)
	expect_equal(
		cohortStudy(fit)$se,
		c(0.1165340, 1.1166070, 0.2457153, 0.7866054),
		tolerance = 1e-6
	)
	expect_equal(
		cohortTimeATTs(fit)$se,
		c(
			0.2783437,
			0.3080887,
			0.3138797,
			0.0000000,
			0.0000000,
			0.4357822,
			0.8711431,
			1.4239600,
			1.9382155,
			0.4301597,
			0.0000000,
			0.6252060,
			0.6743583,
			0.9819020
		),
		tolerance = 1e-6
	)
	# Absolute pin for simultaneousCIs() (do not replace with cohortStudy(fit)$se).
	expect_equal(
		.g400_se_of_sci(
			simultaneousCIs(fit, family = "cohort", alpha = fit$alpha)
		),
		c(0.1165340, 1.1166070, 0.2457153, 0.7866054),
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
