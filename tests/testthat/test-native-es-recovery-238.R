library(testthat)
library(fetwfe)

# Estimator and accessor recovery on native genCoefs(fusion_structure =
# "event_study") truth across MSE, per-cell correlation, and CIs.

# Per-seed MSE ratio (event_study / cohort); NA if treatment block is all zero.
.es_recovery_ratios <- function(G, T, d, N, seeds, density = 0.25) {
	num_treats <- fetwfe:::getNumTreats(G = G, T = T)
	treat_inds <- fetwfe:::getTreatInds(
		G = G,
		T = T,
		d = d,
		num_treats = num_treats
	)
	vapply(
		seeds,
		function(sd) {
			co <- genCoefs(
				G = G,
				T = T,
				d = d,
				density = density,
				eff_size = 2,
				seed = sd,
				fusion_structure = "event_study"
			)
			tb <- co$beta[treat_inds]
			if (all(tb == 0)) {
				return(NA_real_)
			}
			sim <- simulateData(
				co,
				N = N,
				sig_eps_sq = 1,
				sig_eps_c_sq = 0.5,
				seed = sd
			)
			fd <- suppressWarnings(fetwfeWithSimulatedData(
				sim,
				lambda_selection = "bic"
			))
			fe <- suppressWarnings(fetwfeWithSimulatedData(
				sim,
				lambda_selection = "bic",
				fusion_structure = "event_study"
			))
			mean((fe$beta_hat[treat_inds] - tb)^2) /
				mean((fd$beta_hat[treat_inds] - tb)^2)
		},
		numeric(1)
	)
}

test_that("event_study beats cohort on native ES truth at a favorable shape (#238)", {
	skip_on_cran()
	ratios <- .es_recovery_ratios(G = 6, T = 9, d = 1, N = 400, seeds = 1:12)
	expect_gte(sum(is.finite(ratios)), 10L) # not mass-degenerate
	expect_lt(stats::median(ratios, na.rm = TRUE), 1)
})

test_that("event_study fit recovers native ES truth on both transform paths (#238)", {
	skip_on_cran()
	recover_cor <- function(G, T, d, N, sd) {
		num_treats <- fetwfe:::getNumTreats(G = G, T = T)
		treat_inds <- fetwfe:::getTreatInds(
			G = G,
			T = T,
			d = d,
			num_treats = num_treats
		)
		co <- genCoefs(
			G = G,
			T = T,
			d = d,
			density = 0.25,
			eff_size = 2,
			seed = sd,
			fusion_structure = "event_study"
		)
		sim <- simulateData(
			co,
			N = N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = sd
		)
		fe <- suppressWarnings(fetwfeWithSimulatedData(
			sim,
			lambda_selection = "bic",
			fusion_structure = "event_study"
		))
		stats::cor(fe$beta_hat[treat_inds], co$beta[treat_inds])
	}
	expect_gt(recover_cor(6, 9, 1, 400, 10), 0.9) # d > 0 path
	expect_gt(recover_cor(4, 7, 0, 300, 7), 0.9) # d = 0 path
})

test_that("accessors recover and cover native ES truth (#238)", {
	skip_on_cran()
	G <- 6L
	T <- 9L
	d <- 1L
	N <- 400L
	s <- .es_setup(G, T)
	num_treats <- s$num_treats
	first_inds <- s$first_inds
	n_k <- s$n_k
	treat_inds <- fetwfe:::getTreatInds(
		G = G,
		T = T,
		d = d,
		num_treats = num_treats
	)
	event_time <- unlist(lapply(n_k, function(nk) 0:(nk - 1)))

	co <- genCoefs(
		G = G,
		T = T,
		d = d,
		density = 0.25,
		eff_size = 2,
		seed = 10,
		fusion_structure = "event_study"
	)
	true_te <- co$beta[treat_inds]
	true_prof <- as.numeric(tapply(true_te, event_time, mean))
	true_cohort <- vapply(
		seq_len(G),
		function(g) {
			mean(true_te[fetwfe:::.cohort_block_inds(
				g,
				G,
				first_inds,
				num_treats
			)])
		},
		numeric(1)
	)

	sim <- simulateData(
		co,
		N = N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 10
	)
	fit <- suppressWarnings(fetwfeWithSimulatedData(
		sim,
		lambda_selection = "bic",
		fusion_structure = "event_study"
	))

	es <- suppressMessages(eventStudy(fit))
	expect_equal(nrow(es), length(true_prof))
	expect_gt(stats::cor(es$estimate, true_prof), 0.9)

	cs <- suppressMessages(cohortStudy(fit))
	expect_equal(nrow(cs), G)
	expect_gt(stats::cor(cs$estimate, true_cohort), 0.9)

	sci <- suppressMessages(simultaneousCIs(
		fit,
		family = "event_study",
		alpha = 0.05
	))
	expect_lt(sci$pointwise_critical_value, sci$critical_value)
	expect_lte(sci$critical_value, sci$bonferroni_critical_value)
	ci <- sci$ci
	sim_w <- ci$simultaneous_ci_high - ci$simultaneous_ci_low
	pt_w <- ci$pointwise_ci_high - ci$pointwise_ci_low
	expect_true(all(sim_w >= pt_w - 1e-9))
	covered <- true_prof >= ci$simultaneous_ci_low &
		true_prof <= ci$simultaneous_ci_high
	expect_gte(sum(covered), length(true_prof) - 1L)
})
