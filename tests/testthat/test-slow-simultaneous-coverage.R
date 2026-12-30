library(testthat)
library(fetwfe)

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

	# Each replicate sets its own seed, so the number of processes (`MC_CORES`)
	# does not change the result. A replicate that warns or stops returns the
	# message, and one whose process dies returns NULL.
	covered <- parallel::mclapply(
		seeds,
		function(s) {
			tryCatch(
				run_one_rep(s),
				warning = conditionMessage,
				error = conditionMessage
			)
		},
		mc.cores = if (identical(.Platform$OS.type, "windows")) {
			1L
		} else {
			getOption("mc.cores", 1L)
		},
		mc.preschedule = FALSE
	)
	bad <- which(
		!vapply(
			covered,
			function(x) is.logical(x) && length(x) == 1L && !is.na(x),
			logical(1L)
		)
	)
	if (length(bad) > 0L) {
		val <- covered[[bad[1L]]]
		msg <- if (is.character(val) && length(val) == 1L) {
			val
		} else {
			paste(deparse(val), collapse = " ")
		}
		stop("Seed ", seeds[bad[1L]], ": ", msg, call. = FALSE)
	}

	coverage <- mean(unlist(covered))
	# [0.90, 0.99] leaves headroom for finite-sample shrinkage bias at N = 500
	# while catching genuine under- or over-coverage.
	expect_gt(coverage, 0.90)
	expect_lt(coverage, 0.99)
})
