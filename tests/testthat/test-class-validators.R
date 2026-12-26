# Constructor validators (.validate_fetwfe/etwfe/betwfe/twfeCovs): valid fits,
# contracts C1-C8 and C11, slot-set parity, and missing-slot checks.

.validator_fixture_cache <- new.env(parent = emptyenv())
.validator_fixture <- function(q = 0.5, seed = 17052026) {
	key <- paste(q, seed, sep = ":")
	if (!exists(key, envir = .validator_fixture_cache, inherits = FALSE)) {
		sim <- simulateData(
			genCoefs(
				G = 2,
				T = 3,
				d = 2,
				density = 0.5,
				eff_size = 1,
				seed = seed
			),
			N = 80,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = seed
		)
		fx <- list(
			sim = sim,
			fetwfe = suppressWarnings(fetwfeWithSimulatedData(sim, q = q)),
			etwfe = suppressWarnings(etwfeWithSimulatedData(sim)),
			betwfe = suppressWarnings(betwfeWithSimulatedData(sim, q = q)),
			twfeCovs = suppressWarnings(twfeCovsWithSimulatedData(sim))
		)
		assign(key, fx, envir = .validator_fixture_cache)
	}
	get(key, envir = .validator_fixture_cache, inherits = FALSE)
}

test_that("validators accept well-formed objects across q in {0.5, 1}", {
	fx05 <- .validator_fixture(q = 0.5)
	expect_silent(fetwfe:::.validate_fetwfe(fx05$fetwfe))
	expect_silent(fetwfe:::.validate_etwfe(fx05$etwfe))
	expect_silent(fetwfe:::.validate_betwfe(fx05$betwfe))
	expect_silent(fetwfe:::.validate_twfeCovs(fx05$twfeCovs))

	# q = 1 sets calc_ses = FALSE (fetwfe/betwfe only; etwfe/twfeCovs have no q).
	fx1 <- .validator_fixture(q = 1)
	expect_silent(fetwfe:::.validate_fetwfe(fx1$fetwfe))
	expect_silent(fetwfe:::.validate_betwfe(fx1$betwfe))
	expect_false(isTRUE(fx1$fetwfe$internal$calc_ses))
	expect_false(isTRUE(fx1$betwfe$calc_ses))
})

test_that("validators accept well-formed all-zero-theta fallback objects", {
	sim_small <- simulateData(
		genCoefs(
			G = 2,
			T = 3,
			d = 0,
			density = 0.001,
			eff_size = 0.001,
			seed = 42
		),
		N = 30,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 42
	)
	res <- suppressWarnings(fetwfeWithSimulatedData(sim_small, q = 0.5))
	if (isTRUE(res$att_hat == 0)) {
		expect_false(isTRUE(res$att_selected))
		expect_silent(fetwfe:::.validate_fetwfe(res))
	} else {
		skip("seed didn't trigger all-zero fallback; smoke-test only")
	}
})

test_that("C1 SE-consistency: validator catches att_se non-NA when calc_ses is FALSE", {
	fx <- .validator_fixture(q = 1)
	res <- fx$fetwfe
	stopifnot(!isTRUE(res$internal$calc_ses))
	stopifnot(is.na(res$att_se))
	res$att_se <- 1.5
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"C1 SE consistency",
		fixed = TRUE
	)
})

test_that("C1 SE-consistency: validator catches catt_ses non-NA when calc_ses is FALSE", {
	fx <- .validator_fixture(q = 1)
	res <- fx$fetwfe
	stopifnot(!isTRUE(res$internal$calc_ses))
	stopifnot(all(is.na(res$catt_ses)))
	res$catt_ses[1] <- 0.1
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"C1 SE consistency",
		fixed = TRUE
	)
})

test_that("C2 selection-consistency: validator catches inconsistent att_selected", {
	fx <- .validator_fixture(q = 0.5)
	res <- fx$fetwfe
	stopifnot(isTRUE(res$att_selected))
	stopifnot(res$att_hat != 0)
	res$att_selected <- FALSE
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"C2 selection consistency",
		fixed = TRUE
	)
})

test_that("C3 p-value NA: validator catches p_value non-NA when att_se is NA", {
	fx <- .validator_fixture(q = 1)
	res <- fx$fetwfe
	stopifnot(is.na(res$att_se))
	stopifnot(is.na(res$att_p_value))
	res$att_p_value <- 0.05
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"C3 p-value NA",
		fixed = TRUE
	)
})

test_that("C4 catt_df shape: validator catches wrong nrow", {
	fx <- .validator_fixture(q = 0.5)
	res <- fx$fetwfe
	stopifnot(nrow(res$catt_df) == res$R)
	res$catt_df <- res$catt_df[1, , drop = FALSE]
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"C4 catt_df: nrow == G",
		fixed = TRUE
	)
})

test_that("C5 cohort_probs: validator catches wrong length", {
	fx <- .validator_fixture(q = 0.5)
	res <- fx$fetwfe
	stopifnot(length(res$cohort_probs) == res$R)
	res$cohort_probs <- res$cohort_probs[1]
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"C5 cohort_probs length == G",
		fixed = TRUE
	)
})

test_that("C6 dimensions: validator catches beta_hat length mismatch", {
	fx <- .validator_fixture(q = 0.5)
	res <- fx$fetwfe
	stopifnot(length(res$beta_hat) == res$p)
	res$beta_hat <- res$beta_hat[-1]
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"C6 length(beta_hat) == p",
		fixed = TRUE
	)
})

test_that("C7 lambda ordering and model-size bounds: validator checks lambdas and [0, p] sizes", {
	fx <- .validator_fixture(q = 0.5)
	base_res <- fx$fetwfe

	# Non-monotonic in-range model sizes (possible under exact q = 1 lasso
	# dropout/re-entry) are valid (#617).
	non_mono <- base_res
	non_mono$lambda_star_model_size <- min(
		base_res$p,
		base_res$lambda.min_model_size + 1L
	)
	if (non_mono$lambda_star_model_size <= non_mono$lambda.min_model_size) {
		non_mono$lambda.min_model_size <- max(
			0L,
			non_mono$lambda_star_model_size - 1L
		)
	}
	expect_no_error(fetwfe:::.validate_fetwfe(non_mono))

	# All four lambda-ordering contracts fail when violated.
	bad_lmax <- base_res
	bad_lmax$lambda.max <- 0
	expect_error(
		fetwfe:::.validate_fetwfe(bad_lmax),
		"C7 lambda.max finite and > 0",
		fixed = TRUE
	)

	bad_lmin <- base_res
	bad_lmin$lambda.min <- -0.1
	expect_error(
		fetwfe:::.validate_fetwfe(bad_lmin),
		"C7 lambda.min finite and >= 0",
		fixed = TRUE
	)

	bad_order <- base_res
	bad_order$lambda.min <- base_res$lambda.max + 1
	expect_error(
		fetwfe:::.validate_fetwfe(bad_order),
		"C7 lambda.max >= lambda.min",
		fixed = TRUE
	)

	bad_lstar <- base_res
	bad_lstar$lambda_star <- base_res$lambda.max + 1
	expect_error(
		fetwfe:::.validate_fetwfe(bad_lstar),
		"C7 lambda_star in [lambda.min, lambda.max]",
		fixed = TRUE
	)

	# All three model-size slots must be finite integer-valued scalars in [0, p].
	for (slot in c(
		"lambda.max_model_size",
		"lambda_star_model_size",
		"lambda.min_model_size"
	)) {
		expected_msg <- paste0(
			".validate_fetwfe(): contract violation `C7 ",
			slot,
			" integer in [0, p]`"
		)
		for (bad_val in list(
			-1L,
			base_res$p + 1L,
			1.5,
			NA_real_,
			Inf,
			"1",
			TRUE,
			NULL,
			integer(0),
			c(1L, 2L)
		)) {
			bad <- base_res
			bad[slot] <- list(bad_val)
			expect_error(
				fetwfe:::.validate_fetwfe(bad),
				expected_msg,
				fixed = TRUE
			)
		}
	}

	# Verify class tag forwarding on .validate_betwfe() as well.
	bad_betwfe <- fx$betwfe
	bad_betwfe$lambda_star_model_size <- -1L
	expect_error(
		fetwfe:::.validate_betwfe(bad_betwfe),
		".validate_betwfe(): contract violation `C7 lambda_star_model_size integer in [0, p]`",
		fixed = TRUE
	)
})

test_that("C8 type sanity: validator catches malformed se_type", {
	fx <- .validator_fixture(q = 0.5)
	res <- fx$fetwfe
	stopifnot(res$se_type %in% c("default", "cluster"))
	res$se_type <- "standard" # not a valid choice
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"C8 se_type",
		fixed = TRUE
	)
})

test_that("C8 calc_ses: .validate_fetwfe() rejects non-scalar-logical calc_ses (#432)", {
	fx <- .validator_fixture(q = 1)
	fit <- fx$fetwfe
	stopifnot(!isTRUE(fit$internal$calc_ses))
	expect_silent(fetwfe:::.validate_fetwfe(fit))

	bad_values <- list(
		list_val = list(TRUE),
		char_val = "no",
		num_val = 0,
		vec_val = c(TRUE, TRUE),
		empty_val = logical(0)
	)
	for (nm in names(bad_values)) {
		res <- fit
		res$calc_ses <- bad_values[[nm]]
		res$internal$calc_ses <- bad_values[[nm]]
		expect_error(
			fetwfe:::.validate_fetwfe(res),
			"C8 calc_ses is length-1 logical",
			fixed = TRUE,
			info = nm
		)
	}

	# print(show_internal = TRUE) hits C8 via .validate_fetwfe(), not cat().
	res_print <- fit
	res_print$calc_ses <- list(TRUE)
	res_print$internal$calc_ses <- list(TRUE)
	expect_error(
		capture.output(print(res_print, show_internal = TRUE)),
		"C8 calc_ses is length-1 logical",
		fixed = TRUE
	)
})

test_that("C11 calc_ses parity: validator catches top-level calc_ses != internal$calc_ses", {
	fx <- .validator_fixture(q = 0.5)
	res <- fx$fetwfe
	stopifnot(identical(res$calc_ses, res$internal$calc_ses))
	# Flip top-level calc_ses so C1 (reading internal$calc_ses) passes and C11 fires.
	res$calc_ses <- !res$internal$calc_ses
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"C11 calc_ses == internal$calc_ses",
		fixed = TRUE
	)
})

test_that("C11 slot parity: OLS-family validators check top-level vs $internal on all 5 duplicated slots", {
	fx <- .validator_fixture(q = 0.5)
	ols_cases <- list(
		etwfe = list(fit = fx$etwfe, validate = fetwfe:::.validate_etwfe),
		betwfe = list(fit = fx$betwfe, validate = fetwfe:::.validate_betwfe),
		twfeCovs = list(
			fit = fx$twfeCovs,
			validate = fetwfe:::.validate_twfeCovs
		)
	)
	dup_slots <- c("X_ints", "y", "X_final", "y_final", "calc_ses")

	for (cls in names(ols_cases)) {
		fit <- ols_cases[[cls]]$fit
		validate <- ols_cases[[cls]]$validate
		expect_silent(validate(fit))

		for (s in dup_slots) {
			res <- fit
			if (s == "calc_ses") {
				res[[s]] <- !fit$internal[[s]]
			} else if (s %in% c("y", "y_final")) {
				res[[s]][1] <- res[[s]][1] + 1
			} else {
				res[[s]][1, 1] <- res[[s]][1, 1] + 1
			}
			expect_error(
				validate(res),
				paste0("C11 ", s, " == internal$", s),
				fixed = TRUE,
				info = paste(cls, "top-level", s)
			)
		}

		for (s in c("X_final", "y_final")) {
			res <- fit
			if (s == "y_final") {
				res$internal[[s]][1] <- res$internal[[s]][1] + 1
			} else {
				res$internal[[s]][1, 1] <- res$internal[[s]][1, 1] + 1
			}
			expect_error(
				validate(res),
				paste0("C11 ", s, " == internal$", s),
				fixed = TRUE,
				info = paste(cls, "internal", s)
			)
		}
	}
})

test_that("validator expected-slots lists match live names() for all 4 classes", {
	fx <- .validator_fixture(q = 0.5)
	expect_setequal(names(fx$fetwfe), fetwfe:::.EXPECTED_SLOTS_FETWFE)
	expect_setequal(names(fx$etwfe), fetwfe:::.EXPECTED_SLOTS_ETWFE)
	expect_setequal(names(fx$betwfe), fetwfe:::.EXPECTED_SLOTS_BETWFE)
	expect_setequal(names(fx$twfeCovs), fetwfe:::.EXPECTED_SLOTS_TWFECOVS)
	expect_setequal(
		names(fx$fetwfe$internal),
		fetwfe:::.EXPECTED_INTERNAL_SLOTS_FETWFE
	)
	expect_setequal(
		names(fx$etwfe$internal),
		fetwfe:::.EXPECTED_INTERNAL_SLOTS_ETWFE
	)
	expect_setequal(
		names(fx$betwfe$internal),
		fetwfe:::.EXPECTED_INTERNAL_SLOTS_BETWFE
	)
	expect_setequal(
		names(fx$twfeCovs$internal),
		fetwfe:::.EXPECTED_INTERNAL_SLOTS_TWFECOVS
	)
})

test_that("validator catches NULL key slots across all 4 classes", {
	fx <- .validator_fixture(q = 0.5)
	res_f <- fx$fetwfe
	res_f$catt_df <- NULL
	expect_error(
		fetwfe:::.validate_fetwfe(res_f),
		"Missing slot(s): catt_df",
		fixed = TRUE
	)

	res_e <- fx$etwfe
	res_e$cohort_probs_overall <- NULL
	expect_error(
		fetwfe:::.validate_etwfe(res_e),
		"Missing slot(s): cohort_probs_overall",
		fixed = TRUE
	)

	res_b <- fx$betwfe
	res_b$lambda_star <- NULL
	expect_error(
		fetwfe:::.validate_betwfe(res_b),
		"Missing slot(s): lambda_star",
		fixed = TRUE
	)

	res_t <- fx$twfeCovs
	res_t$se_type <- NULL
	expect_error(
		fetwfe:::.validate_twfeCovs(res_t),
		"Missing slot(s): se_type",
		fixed = TRUE
	)
})

test_that("validator catches missing internal sub-slot on fetwfe", {
	fx <- .validator_fixture(q = 0.5)
	res <- fx$fetwfe
	res$internal$theta_hat <- NULL
	expect_error(
		fetwfe:::.validate_fetwfe(res),
		"in `internal`",
		fixed = TRUE
	)
})
