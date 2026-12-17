library(testthat)
library(fetwfe)

# Internal-slot parity (#144): all four estimators expose `$internal` with
# the canonical inner slots. For the three OLS-family estimators
# (etwfe / betwfe / twfeCovs), the same five inner slots are also
# duplicated at top level for backward compat ("pure additive" strategy);
# `$internal` is the canonical access path going forward and the only
# location for these slots on `fetwfe` results.

.parity_setup <- function() {
	set.seed(2026)
	coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
	# coefs built without a seed: continue the ambient RNG (seed = NA, #250).
	dat <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	dat
}

# ----------------------------------------------------------------------
# 1) All four estimators expose `$internal` with the canonical inner
#    slots. fetwfe additionally carries `theta_hat` (bridge-selection
#    parameter); the OLS-family does not.
# ----------------------------------------------------------------------

test_that("all four estimators expose `$internal` with the canonical inner slots", {
	sim <- .parity_setup()
	res_fe <- fetwfeWithSimulatedData(sim)
	res_et <- etwfeWithSimulatedData(sim)
	res_be <- betwfeWithSimulatedData(sim)
	res_tc <- twfeCovsWithSimulatedData(sim)

	expected_ols <- c("X_ints", "y", "X_final", "y_final", "calc_ses")
	expected_fe <- c(expected_ols, "theta_hat")

	expect_true(!is.null(res_fe$internal))
	expect_true(all(expected_fe %in% names(res_fe$internal)))

	for (res in list(res_et, res_be, res_tc)) {
		expect_true(!is.null(res$internal))
		expect_true(all(expected_ols %in% names(res$internal)))
	}
})

# ----------------------------------------------------------------------
# 2) Pure additive: for the OLS-family, `$internal` slots equal the
#    top-level slots (same value, different access path). Regression
#    guard against silent drift between the two paths.
# ----------------------------------------------------------------------

test_that("OLS-family: $internal slots equal top-level slots (parity)", {
	sim <- .parity_setup()
	for (res in list(
		etwfeWithSimulatedData(sim),
		betwfeWithSimulatedData(sim),
		twfeCovsWithSimulatedData(sim)
	)) {
		expect_identical(res$internal$X_ints, res$X_ints)
		expect_identical(res$internal$y, res$y)
		expect_identical(res$internal$X_final, res$X_final)
		expect_identical(res$internal$y_final, res$y_final)
		expect_identical(res$internal$calc_ses, res$calc_ses)
	}
})

# ----------------------------------------------------------------------
# 3) fetwfe: inner slots are EXCLUSIVELY under `$internal` EXCEPT
#    `calc_ses` (added at top level in #180 / PR-D IB1 for parity with
#    the OLS-family). Documents the post-#180 asymmetry: fetwfe gates
#    `X_ints` / `y` / `X_final` / `y_final` / `theta_hat` / `variance_components` /
#    `first_year` through `$internal` as the only access path, but
#    `calc_ses` is duplicated at top level to match `etwfe()` /
#    `betwfe()` / `twfeCovs()`. The pre-#180 test ("$internal slots
#    are NOT duplicated at top level") explicitly locked the
#    calc_ses-included asymmetry; this rewrite reflects the IB1
#    parity-closing.
# ----------------------------------------------------------------------

test_that("fetwfe: $internal slots are NOT duplicated at top level (except calc_ses, #180)", {
	sim <- .parity_setup()
	res <- fetwfeWithSimulatedData(sim)
	expect_true(!is.null(res$internal$X_ints))
	# Use `[[` (exact match) -- `$` does partial matching, so `res$y`
	# would match `res$y_mean` (a real top-level slot) and produce a
	# false positive here.
	expect_null(res[["X_ints"]])
	expect_null(res[["y"]])
	expect_null(res[["X_final"]])
	expect_null(res[["y_final"]])
	expect_null(res[["theta_hat"]])
	# IB1 (#180): calc_ses IS duplicated at top level for parity with
	# the OLS-family; lock the parity invariant (mirrors the OLS-family
	# `expect_identical(res$internal$calc_ses, res$calc_ses)` at the
	# OLS-family-parity test above).
	expect_identical(res$internal$calc_ses, res$calc_ses)
})

# ----------------------------------------------------------------------
# 4) Validators enforce the new contract: if `$internal` is dropped from
#    the constructed object, the validator stops with a structured
#    error.
# ----------------------------------------------------------------------

test_that("validators enforce `$internal` presence for OLS-family", {
	sim <- .parity_setup()
	for (entry in list(
		list(res = etwfeWithSimulatedData(sim), fn = fetwfe:::.validate_etwfe),
		list(
			res = betwfeWithSimulatedData(sim),
			fn = fetwfe:::.validate_betwfe
		),
		list(
			res = twfeCovsWithSimulatedData(sim),
			fn = fetwfe:::.validate_twfeCovs
		)
	)) {
		bad <- entry$res
		bad$internal <- NULL
		expect_error(
			entry$fn(bad),
			"Missing slot.*internal"
		)
	}
})

test_that("validators enforce inner-slot presence for OLS-family", {
	sim <- .parity_setup()
	for (entry in list(
		list(res = etwfeWithSimulatedData(sim), fn = fetwfe:::.validate_etwfe),
		list(
			res = betwfeWithSimulatedData(sim),
			fn = fetwfe:::.validate_betwfe
		),
		list(
			res = twfeCovsWithSimulatedData(sim),
			fn = fetwfe:::.validate_twfeCovs
		)
	)) {
		bad <- entry$res
		bad$internal$X_ints <- NULL
		expect_error(
			entry$fn(bad),
			"Missing slot.*X_ints"
		)
	}
})

# ----------------------------------------------------------------------
# 5) Unvalidated internal consumers read `$internal`, not top-level slots,
#    and legacy class-dispatch shims are absent (#614 item C2).
# ----------------------------------------------------------------------

test_that("unvalidated consumers read $internal rather than top-level duplicates (#614)", {
	sim <- .parity_setup()
	fits <- list(
		etwfe = etwfeWithSimulatedData(sim),
		betwfe = betwfeWithSimulatedData(sim),
		twfeCovs = twfeCovsWithSimulatedData(sim)
	)

	# twfeCovs print() passes include_event_study = FALSE and bypasses
	# .validate_twfeCovs(), so show_internal = TRUE exercises .print_estimator_output()
	# directly when top-level duplicates are NULLed.
	twfe_fit <- fits$twfeCovs
	twfe_mut <- twfe_fit
	twfe_mut$X_ints <- NULL
	twfe_mut$y <- NULL
	twfe_mut$calc_ses <- NULL
	expect_identical(
		capture.output(print(twfe_mut, show_internal = TRUE)),
		capture.output(print(twfe_fit, show_internal = TRUE))
	)

	# Exact `[[` indexing in `.print_estimator_output()`: removing `internal$y`
	# must report length 0 rather than partially matching `internal$y_final`.
	twfe_no_y <- twfe_fit
	twfe_no_y$internal$y <- NULL
	out_no_y <- capture.output(print(twfe_no_y, show_internal = TRUE))
	expect_true(any(grepl("y length\\s*:\\s*0\\b", out_no_y)))

	for (cls in names(fits)) {
		fit <- fits[[cls]]
		mut <- fit
		mut$X_ints <- NULL
		mut$y <- NULL
		mut$calc_ses <- NULL

		tv_mut <- fetwfe:::.fit_time_values(mut)
		expect_false(is.null(tv_mut), info = cls)
		expect_identical(tv_mut, fetwfe:::.fit_time_values(fit), info = cls)

		hd_fit <- fit
		hd_fit$p <- hd_fit$N * hd_fit$T
		hd_fit$ci_type <- "simultaneous"
		hd_fit$catt_band_applied <- TRUE
		hd_fit$internal$calc_ses <- TRUE
		hd_fit$calc_ses <- TRUE

		hd_mut <- hd_fit
		hd_mut$calc_ses <- NULL

		notice_fit <- fetwfe:::.highdim_notice_from_fit(hd_fit)
		expect_false(is.null(notice_fit), info = cls)
		expect_identical(
			fetwfe:::.highdim_notice_from_fit(hd_mut),
			notice_fit,
			info = cls
		)

		if (cls == "twfeCovs") {
			sum_notice_fit <- summary(hd_fit)$highdim_band_notice
			expect_false(is.null(sum_notice_fit))
			expect_identical(
				summary(hd_mut)$highdim_band_notice,
				sum_notice_fit
			)
		}
	}
})

test_that("removed internal shims and path-extractor formals are absent (#614)", {
	ns_names <- ls(asNamespace("fetwfe"), all.names = TRUE)
	expect_false(".get_X_ints" %in% ns_names)
	expect_false(
		any(
			c("X_ints_path", "y_path", "calc_ses_path") %in%
				names(formals(fetwfe:::.print_estimator_output))
		)
	)
	expect_false(
		"calc_ses_path" %in% names(formals(fetwfe:::.check_se_consistency))
	)
})

# Scans all namespace functions for parse(), and scans the listed functions for
# literal $ / [[ extractions of the five duplicated slots off x or the first
# formal.
test_that("namespace AST has no parse() calls and no top-level duplicated-slot reads in unified consumers (#614)", {
	fns <- .ns_functions("fetwfe")

	parse_hits <- character(0)
	for (nm in names(fns)) {
		for (expr in .ns_code_exprs(fns[[nm]])) {
			.ns_walk_ast(expr, function(node, ancestors) {
				if (.ns_is_call_to(node, "parse")) {
					parse_hits <<- c(
						parse_hits,
						paste0(nm, ": ", paste(deparse(node), collapse = " "))
					)
				}
			})
		}
	}
	expect_identical(parse_hits, character(0))

	target_fns <- c(
		".augment_estimator_output",
		".fit_time_values",
		".check_se_consistency",
		".check_c6_dims",
		".check_for_event_study",
		".check_for_simultaneous_cis",
		".highdim_notice_from_fit",
		".print_estimator_output",
		"print.fetwfe",
		"print.fetwfe_etwfe",
		"print.betwfe",
		"print.twfeCovs",
		"cohortTimeATTs",
		".event_study_core",
		".simultaneous_cis_impl",
		".simultaneous_cis_bootstrap_dispatch",
		".finalize_ci_type",
		".validate_fetwfe",
		".validate_etwfe",
		".validate_betwfe",
		".validate_twfeCovs"
	)
	expect_identical(setdiff(target_fns, names(fns)), character(0))

	dup_slots <- c("X_ints", "y", "X_final", "y_final", "calc_ses")
	toplevel_hits <- character(0)
	for (nm in intersect(target_fns, names(fns))) {
		f <- fns[[nm]]
		fit_syms <- unique(c(names(formals(f))[1], "x"))
		for (expr in .ns_code_exprs(f)) {
			.ns_walk_ast(expr, function(node, ancestors) {
				if (
					.ns_is_call_to(node, c("$", "[[")) &&
						length(node) >= 3L &&
						is.symbol(node[[2]]) &&
						as.character(node[[2]]) %in% fit_syms
				) {
					slot_node <- node[[3]]
					slot_name <- if (is.symbol(slot_node)) {
						as.character(slot_node)
					} else if (
						is.character(slot_node) && length(slot_node) == 1L
					) {
						slot_node
					} else {
						NA_character_
					}
					if (!is.na(slot_name) && slot_name %in% dup_slots) {
						toplevel_hits <<- c(
							toplevel_hits,
							paste0(
								nm,
								": ",
								paste(deparse(node), collapse = " ")
							)
						)
					}
				}
			})
		}
	}
	expect_identical(toplevel_hits, character(0))
})
