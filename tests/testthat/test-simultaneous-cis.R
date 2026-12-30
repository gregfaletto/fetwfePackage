library(testthat)
library(fetwfe)

make_simul_cis_panel <- function(
	seed = 7,
	G = 3,
	T = 6,
	d = 2,
	N = 200,
	eff_size = 2
) {
	coefs <- genCoefs(
		G = G,
		T = T,
		d = d,
		density = 0.5,
		eff_size = eff_size,
		seed = seed
	)
	list(
		coefs = coefs,
		sim = simulateData(
			coefs,
			N = N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = seed
		)
	)
}

.simul_cis_g5_cache <- new.env(parent = emptyenv())
.simul_cis_g5_fixture <- function() {
	if (!exists("fx", envir = .simul_cis_g5_cache, inherits = FALSE)) {
		fixture <- make_simul_cis_panel(G = 5, T = 6, d = 2, N = 200)
		fx <- list(
			sim = fixture$sim,
			fit = fetwfeWithSimulatedData(fixture$sim)
		)
		assign("fx", fx, envir = .simul_cis_g5_cache)
	}
	get("fx", envir = .simul_cis_g5_cache, inherits = FALSE)
}

test_that("simultaneousCIs resolves K correctly for each family", {
	fx <- .simul_cis_g5_fixture()
	fit <- fx$fit

	expect_identical(simultaneousCIs(fit, family = "cohort")$K, 5L)
	expect_identical(simultaneousCIs(fit, family = "event_study")$K, 5L)
	expect_identical(
		simultaneousCIs(fit, family = "all_post_treatment")$K,
		as.integer(length(fit$treat_inds))
	)

	sci <- simultaneousCIs(fit, family = "event_study")
	expect_s3_class(sci, "simultaneous_cis")
	expect_true(is.data.frame(sci$ci))
	expect_identical(nrow(sci$ci), sci$K)
	expect_identical(
		colnames(sci$ci),
		c(
			"effect",
			"estimate",
			"simultaneous_ci_low",
			"simultaneous_ci_high",
			"pointwise_ci_low",
			"pointwise_ci_high"
		)
	)

	fit_q1 <- fetwfeWithSimulatedData(
		fx$sim,
		q = 1,
		lambda_selection = "bic"
	)
	expect_error(
		simultaneousCIs(fit_q1, family = "event_study"),
		"calc_ses = FALSE"
	)
})

test_that("simultaneousCIs critical value: pointwise < simultaneous < Bonferroni", {
	fit <- .simul_cis_g5_fixture()$fit

	sci <- simultaneousCIs(fit, family = "event_study", alpha = 0.05)
	expect_gte(sci$K, 3L)
	expect_lt(sci$pointwise_critical_value, sci$critical_value)
	expect_lt(sci$critical_value, sci$bonferroni_critical_value)

	sci_10 <- simultaneousCIs(fit, family = "event_study", alpha = 0.10)
	sci_05 <- simultaneousCIs(fit, family = "event_study", alpha = 0.05)
	sci_01 <- simultaneousCIs(fit, family = "event_study", alpha = 0.01)
	expect_lt(sci_10$critical_value, sci_05$critical_value)
	expect_lt(sci_05$critical_value, sci_01$critical_value)

	# m = K makes the reported Bonferroni value the upper end of the critical
	# value's clamp (#551), so these check that neither end binds.
	expect_identical(sum(is.finite(sci_10$adjusted_p_values)), sci_10$K)
	expect_lt(sci_10$pointwise_critical_value, sci_10$critical_value)
	expect_lt(sci_10$critical_value, sci_10$bonferroni_critical_value)
	expect_identical(sum(is.finite(sci_01$adjusted_p_values)), sci_01$K)
	expect_lt(sci_01$pointwise_critical_value, sci_01$critical_value)
	expect_lt(sci_01$critical_value, sci_01$bonferroni_critical_value)

	# Per-point SE implied by the pointwise CI must match eventStudy().
	es <- eventStudy(fit)
	implied_se <- (sci$ci$pointwise_ci_high - sci$ci$estimate) /
		sci$pointwise_critical_value
	expect_equal(unname(implied_se), unname(es$se), tolerance = 1e-10)
})

.parse_slow_test_cores <- function(
	raw = Sys.getenv("FETWFE_SLOW_TESTS_CORES", unset = "")
) {
	if (!is.character(raw) || length(raw) != 1L || is.na(raw)) {
		stop(
			"FETWFE_SLOW_TESTS_CORES must be a single non-NA character string.",
			call. = FALSE
		)
	}
	trimmed <- trimws(raw)
	if (!nzchar(trimmed)) {
		return(1L)
	}
	if (!grepl("^[0-9]+$", trimmed)) {
		stop(
			sprintf(
				"FETWFE_SLOW_TESTS_CORES must be a positive integer; got '%s'.",
				raw
			),
			call. = FALSE
		)
	}
	parsed <- suppressWarnings(as.integer(trimmed))
	if (is.na(parsed) || parsed < 1L) {
		stop(
			sprintf(
				"FETWFE_SLOW_TESTS_CORES must be a positive integer; got '%s'.",
				raw
			),
			call. = FALSE
		)
	}
	parsed
}

.run_replicates <- function(
	seeds,
	fn,
	mc_cores = 1L,
	os_type = .Platform$OS.type
) {
	worker_fn <- function(seed_i) {
		warns <- character(0)
		val <- withCallingHandlers(
			tryCatch(
				fn(seed_i),
				error = function(e) {
					structure(
						list(message = conditionMessage(e)),
						class = "fetwfe_replicate_error"
					)
				}
			),
			warning = function(w) {
				warns <<- c(warns, conditionMessage(w))
				invokeRestart("muffleWarning")
			}
		)
		list(value = val, warnings = warns)
	}
	res_list <- if (mc_cores > 1L && identical(os_type, "unix")) {
		parallel::mclapply(
			seeds,
			worker_fn,
			mc.cores = mc_cores,
			mc.preschedule = TRUE
		)
	} else {
		lapply(seeds, worker_fn)
	}
	out <- logical(length(res_list))
	for (i in seq_along(res_list)) {
		entry <- res_list[[i]]
		for (w_msg in entry$warnings) {
			warning(
				sprintf("Replicate %d (seed %s): %s", i, seeds[i], w_msg),
				call. = FALSE
			)
		}
		x <- entry$value
		if (inherits(x, "fetwfe_replicate_error")) {
			stop(
				sprintf(
					"Replicate %d (seed %s) failed: %s",
					i,
					seeds[i],
					x$message
				),
				call. = FALSE
			)
		}
		if (!(is.logical(x) && length(x) == 1L && !is.na(x))) {
			stop(
				sprintf(
					"Replicate %d (seed %s) returned invalid result: %s",
					i,
					seeds[i],
					paste(deparse(x), collapse = " ")
				),
				call. = FALSE
			)
		}
		out[i] <- x
	}
	out
}

test_that("slow-test parallel helper parses cores and reports errors cleanly", {
	old_cores <- Sys.getenv("FETWFE_SLOW_TESTS_CORES", unset = NA_character_)
	on.exit(
		{
			if (is.na(old_cores)) {
				Sys.unsetenv("FETWFE_SLOW_TESTS_CORES")
			} else {
				Sys.setenv(FETWFE_SLOW_TESTS_CORES = old_cores)
			}
		},
		add = TRUE
	)
	Sys.unsetenv("FETWFE_SLOW_TESTS_CORES")
	expect_identical(.parse_slow_test_cores(), 1L)
	Sys.setenv(FETWFE_SLOW_TESTS_CORES = "4")
	expect_identical(.parse_slow_test_cores(), 4L)

	expect_identical(.parse_slow_test_cores(""), 1L)
	expect_identical(.parse_slow_test_cores("   "), 1L)
	expect_identical(.parse_slow_test_cores("4"), 4L)
	expect_identical(.parse_slow_test_cores(" 2 "), 2L)

	for (bad in list("0", "-1", "abc", "2.5", "999999999999")) {
		expect_error(
			.parse_slow_test_cores(bad),
			sprintf("positive integer; got '%s'.", bad),
			fixed = TRUE
		)
	}
	expect_error(
		.parse_slow_test_cores(1L),
		"non-NA character",
		fixed = TRUE
	)
	expect_error(
		.parse_slow_test_cores(NA_character_),
		"non-NA character",
		fixed = TRUE
	)
	expect_error(
		.parse_slow_test_cores(c("1", "2")),
		"non-NA character",
		fixed = TRUE
	)

	seeds_small <- c(101L, 102L, 103L, 104L)
	det_fn <- function(s) (s %% 2L) == 1L
	expect_identical(
		.run_replicates(seeds_small, det_fn, mc_cores = 1L),
		c(TRUE, FALSE, TRUE, FALSE)
	)
	expect_identical(
		.run_replicates(integer(0), det_fn, mc_cores = 1L),
		logical(0)
	)

	parent_pid <- Sys.getpid()
	expect_identical(
		.run_replicates(
			1:2,
			function(s) Sys.getpid() != parent_pid,
			mc_cores = 1L
		),
		c(FALSE, FALSE)
	)
	expect_identical(
		.run_replicates(
			1:2,
			function(s) Sys.getpid() != parent_pid,
			mc_cores = 4L,
			os_type = "windows"
		),
		c(FALSE, FALSE)
	)

	warn_fn <- function(s) {
		if (identical(s, 102L)) {
			warning("rep warn 1")
			warning("rep warn 2")
		}
		TRUE
	}
	res_w1 <- NULL
	ws1 <- testthat::capture_warnings(
		res_w1 <- .run_replicates(seeds_small, warn_fn, mc_cores = 1L)
	)
	expect_identical(
		ws1,
		c(
			"Replicate 2 (seed 102): rep warn 1",
			"Replicate 2 (seed 102): rep warn 2"
		)
	)
	expect_identical(res_w1, rep(TRUE, 4L))

	boom_fn <- function(s) {
		if (identical(s, 104L)) {
			stop("boom")
		}
		TRUE
	}
	expect_no_warning(
		expect_error(
			.run_replicates(seeds_small, boom_fn, mc_cores = 1L),
			"Replicate 4 (seed 104) failed: boom",
			fixed = TRUE
		)
	)
	expect_no_warning(
		expect_error(
			.run_replicates(
				seeds_small,
				function(s) if (identical(s, 103L)) NULL else TRUE,
				mc_cores = 1L
			),
			"Replicate 3 (seed 103) returned invalid result: NULL",
			fixed = TRUE
		)
	)
	expect_no_warning(
		expect_error(
			.run_replicates(
				seeds_small,
				function(s) if (identical(s, 102L)) NA else TRUE,
				mc_cores = 1L
			),
			"Replicate 2 (seed 102) returned invalid result: NA",
			fixed = TRUE
		)
	)
	expect_no_warning(
		expect_error(
			.run_replicates(
				seeds_small,
				function(s) if (identical(s, 102L)) 1L else TRUE,
				mc_cores = 1L
			),
			"Replicate 2 (seed 102) returned invalid result: 1L",
			fixed = TRUE
		)
	)
	expect_no_warning(
		expect_error(
			.run_replicates(
				seeds_small,
				function(s) if (identical(s, 103L)) c(TRUE, FALSE) else TRUE,
				mc_cores = 1L
			),
			"Replicate 3 (seed 103) returned invalid result: c(TRUE, FALSE)",
			fixed = TRUE
		)
	)

	if (
		identical(Sys.getenv("NOT_CRAN"), "true") &&
			identical(.Platform$OS.type, "unix")
	) {
		expect_identical(
			.run_replicates(seeds_small, det_fn, mc_cores = 2L),
			c(TRUE, FALSE, TRUE, FALSE)
		)
		expect_identical(
			.run_replicates(integer(0), det_fn, mc_cores = 2L),
			logical(0)
		)
		expect_identical(
			.run_replicates(
				1:2,
				function(s) Sys.getpid() != parent_pid,
				mc_cores = 2L
			),
			c(TRUE, TRUE)
		)
		res_w2 <- NULL
		ws2 <- testthat::capture_warnings(
			res_w2 <- .run_replicates(seeds_small, warn_fn, mc_cores = 2L)
		)
		expect_identical(
			ws2,
			c(
				"Replicate 2 (seed 102): rep warn 1",
				"Replicate 2 (seed 102): rep warn 2"
			)
		)
		expect_identical(res_w2, rep(TRUE, 4L))
		expect_no_warning(
			expect_error(
				.run_replicates(seeds_small, boom_fn, mc_cores = 2L),
				"Replicate 4 (seed 104) failed: boom",
				fixed = TRUE
			)
		)
	}
})

# N = 500 keeps finite-sample shrinkage bias small so the band isolates FWER.
test_that("simultaneousCIs achieves ~nominal simultaneous coverage", {
	skip_on_cran()
	skip_if_not(
		identical(tolower(Sys.getenv("FETWFE_SLOW_TESTS")), "true"),
		"Slow 500-rep Monte Carlo coverage test; set FETWFE_SLOW_TESTS=true to run"
	)

	R_ <- 3L
	T_ <- 6L
	d_ <- 2L
	N_ <- 500L
	coefs_master <- genCoefs(
		G = R_,
		T = T_,
		d = d_,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	num_treats <- fetwfe:::getNumTreats(G = R_, T = T_)
	treat_inds_truth <- fetwfe:::getTreatInds(
		G = R_,
		T = T_,
		d = d_,
		num_treats = num_treats
	)
	tes_truth <- coefs_master$beta[treat_inds_truth]
	first_inds_truth <- fetwfe:::getFirstInds(G = R_, T = T_)
	event_times <- 0:(T_ - 2L)

	seeds <- seq(101L, 600L)
	run_one_rep <- function(seed_i) {
		sim_i <- simulateData(
			coefs_master,
			N = N_,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = seed_i
		)
		fit_i <- fetwfeWithSimulatedData(sim_i)
		sci_i <- simultaneousCIs(fit_i, family = "event_study", alpha = 0.05)

		cpo_i <- fit_i$cohort_probs_overall
		offs_i <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
			fit_i,
			G = R_,
			T = T_
		)
		coh_off_i <- offs_i$cohort_offsets_int

		truth_e <- numeric(length(event_times))
		for (kk in seq_along(event_times)) {
			e <- event_times[kk]
			V_e <- which(coh_off_i <= T_ - e)
			weights_Ve <- cpo_i[V_e] / sum(cpo_i[V_e])
			truth_e[kk] <- sum(
				weights_Ve * tes_truth[first_inds_truth[V_e] + e]
			)
		}

		all(
			truth_e >= sci_i$ci$simultaneous_ci_low &
				truth_e <= sci_i$ci$simultaneous_ci_high
		)
	}

	mc_cores <- .parse_slow_test_cores()
	covered <- .run_replicates(seeds, run_one_rep, mc_cores = mc_cores)

	coverage <- mean(covered)
	# [0.90, 0.99] leaves headroom for finite-sample shrinkage bias at N = 500
	# while catching genuine under- or over-coverage.
	expect_gt(coverage, 0.90)
	expect_lt(coverage, 0.99)
})

test_that("simultaneousCIs is deterministic and does not perturb caller RNG", {
	fit <- .simul_cis_g5_fixture()$fit

	sci1 <- simultaneousCIs(fit, family = "event_study", alpha = 0.05)
	sci2 <- simultaneousCIs(fit, family = "event_study", alpha = 0.05)
	expect_equal(sci1, sci2)

	set.seed(42L)
	invisible(simultaneousCIs(fit, family = "event_study"))
	a <- rnorm(1)
	set.seed(42L)
	b <- rnorm(1)
	expect_identical(a, b)
})

test_that("simultaneousCIs handles custom contrasts and validates them", {
	fixture <- make_simul_cis_panel(G = 3, T = 6, d = 2, N = 200)
	fit <- fetwfeWithSimulatedData(fixture$sim, lambda_selection = "bic")
	num_treats <- length(fit$treat_inds)

	C <- matrix(0, nrow = 2, ncol = num_treats)
	C[1, 1] <- 1
	C[2, num_treats] <- 1
	sci <- simultaneousCIs(fit, family = "custom", contrasts = C)
	expect_identical(nrow(sci$ci), 2L)
	expect_identical(sci$K, 2L)
	expect_equal(
		sci$ci$estimate,
		as.numeric(C %*% fit$beta_hat[fit$treat_inds])
	)

	C_identity <- diag(num_treats)
	sci_id <- simultaneousCIs(fit, family = "custom", contrasts = C_identity)
	expect_equal(
		sci_id$ci$estimate,
		unname(fit$beta_hat[fit$treat_inds])
	)

	expect_error(
		simultaneousCIs(fit, family = "custom", contrasts = NULL),
		"requires a `contrasts`"
	)
	expect_error(
		simultaneousCIs(fit, family = "custom", contrasts = matrix(0, 2, 99)),
		"num_treats"
	)
	expect_error(
		simultaneousCIs(
			fit,
			family = "custom",
			contrasts = matrix(NA_real_, 2, num_treats)
		),
		"finite"
	)
	expect_error(
		simultaneousCIs(
			fit,
			family = "custom",
			contrasts = matrix(0, 0, num_treats)
		),
		"at least one row"
	)
})

# twfeCovs pools by cohort, so only cohort/custom families are defined.
test_that("simultaneousCIs dispatches across all four estimator classes", {
	fixture <- make_simul_cis_panel(G = 3, T = 6, d = 2, N = 200)

	for (fit in list(
		etwfeWithSimulatedData(fixture$sim),
		betwfeWithSimulatedData(fixture$sim, lambda_selection = "bic")
	)) {
		es <- eventStudy(fit)
		sci <- simultaneousCIs(fit, family = "event_study")
		implied_se <- (sci$ci$pointwise_ci_high - sci$ci$estimate) /
			sci$pointwise_critical_value
		expect_equal(unname(implied_se), unname(es$se), tolerance = 1e-9)
	}

	ft <- twfeCovsWithSimulatedData(fixture$sim)
	sci_c <- simultaneousCIs(ft, family = "cohort")
	expect_identical(sci_c$K, as.integer(ft$G))
	expect_equal(
		sci_c$ci$estimate,
		unname(ft$catt_df$estimate)
	)
	implied_se_c <- (sci_c$ci$pointwise_ci_high - sci_c$ci$estimate) /
		sci_c$pointwise_critical_value
	expect_equal(unname(implied_se_c), unname(ft$catt_df$se), tolerance = 1e-9)

	expect_error(
		simultaneousCIs(ft, family = "event_study"),
		"not defined for a twfeCovs"
	)
	expect_error(
		simultaneousCIs(ft, family = "all_post_treatment"),
		"not defined for a twfeCovs"
	)
})

test_that("simultaneousCIs errors with a clear message when mvtnorm is absent", {
	skip_if(
		packageVersion("testthat") < "3.2.0",
		"with_mocked_bindings() requires testthat >= 3.2.0"
	)

	fit <- .simul_cis_g5_fixture()$fit
	expect_gt(length(fit$treat_inds), 1L)

	with_missing_package(
		"mvtnorm",
		expect_error(
			simultaneousCIs(fit, family = "event_study"),
			"mvtnorm.*package is required"
		)
	)
})
