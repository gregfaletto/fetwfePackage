library(testthat)
library(fetwfe)

# Covariate-dependent cohort-assignment DGPs (marginal, multinomial, ordered)
# and assignment_interactions support.

test_that("marginal DGP: matches v1.13.x at default assignment_type", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 42
	)
	expect_identical(coefs$assignment_type, "marginal")
	expect_null(coefs$assignment_coefs)

	sim <- simulateData(
		coefs,
		N = 100,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 42
	)
	expect_equal(nrow(sim$pdata), 100 * 5)
	expect_identical(sim$assignments, c(31L, 29L, 18L, 22L))
	expect_identical(sim$indep_counts, c(24L, 30L, 19L, 27L))
	expect_equal(
		sim$pdata$y[1:3],
		c(1.249801325615, -3.167719220623, -3.455029448642),
		tolerance = 1e-9
	)
})

test_that("multinomial DGP: empirical cohort proportions converge to MC expectation", {
	skip_on_cran()
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "multinomial",
		assignment_strength = 1.0,
		seed = 42
	)
	sim <- simulateData(
		coefs,
		N = 10000,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 42
	)
	empirical_probs <- sim$assignments / sum(sim$assignments)
	expected_probs <- fetwfe:::.expected_cohort_probs(
		coefs$assignment_coefs,
		d = 2,
		distribution = "gaussian",
		M = 50000L,
		seed = 99L
	)
	expect_equal(
		as.numeric(empirical_probs),
		as.numeric(expected_probs),
		tolerance = 0.03
	)
})

test_that("ordered DGP: empirical cohort proportions match cutpoint structure", {
	skip_on_cran()
	# Root-find cutpoints keep marginal cohort probabilities near uniform 1/(G+1).
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "ordered",
		assignment_strength = 1.0,
		seed = 42
	)
	sim <- simulateData(
		coefs,
		N = 10000,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 42
	)
	empirical_probs <- sim$assignments / sum(sim$assignments)
	expect_equal(
		as.numeric(empirical_probs),
		rep(1 / 4, 4),
		tolerance = 0.03
	)
})

test_that("FETWFE smoke test: fits run cleanly on multinomial and ordered DGPs", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	for (type in c("multinomial", "ordered")) {
		coefs <- genCoefs(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			assignment_type = type,
			assignment_strength = 1.0,
			seed = 42
		)
		sim <- simulateData(
			coefs,
			N = 200,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 42
		)
		fit <- suppressWarnings(fetwfe(
			pdata = sim$pdata,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = c("cov1", "cov2")
		))
		expect_true(
			is.finite(fit$att_hat),
			info = paste0("att_hat not finite for type = ", type)
		)
		expect_true(
			is.finite(fit$att_se),
			info = paste0("att_se not finite for type = ", type)
		)
		expect_gt(fit$att_se, 0)
	}
})

test_that("getTes returns propensity-weighted att_true under multinomial DGP", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "multinomial",
		assignment_strength = 1.5,
		seed = 42
	)
	tes <- getTes(coefs)
	# Independent MC reference at a fresh seed (99L).
	set.seed(99L)
	X_ref <- matrix(rnorm(50000 * 2), nrow = 50000, ncol = 2)
	probs_ref <- fetwfe:::.compute_cohort_prob_matrix(
		X_ref,
		coefs$assignment_coefs
	)
	expected_ref <- colMeans(probs_ref)
	treated_probs_ref <- expected_ref[2:4]
	cohort_weights_ref <- as.numeric(
		treated_probs_ref / sum(treated_probs_ref)
	)
	att_ref <- sum(cohort_weights_ref * tes$actual_cohort_tes)
	expect_equal(tes$att_true, att_ref, tolerance = 0.02)
	expect_equal(
		tes$cohort_weights,
		cohort_weights_ref,
		tolerance = 0.02
	)
	# Confirm cohort_weights are non-uniform so propensity weighting is exercised.
	expect_false(
		isTRUE(all.equal(tes$cohort_weights, rep(1 / 3, 3), tolerance = 0.01))
	)
})

test_that("high-strength assignment: covariates strongly predict cohort", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "multinomial",
		assignment_strength = 10.0,
		seed = 42
	)
	X_test <- matrix(rnorm(500 * 2), nrow = 500, ncol = 2)
	probs <- fetwfe:::.compute_cohort_prob_matrix(
		X_test,
		coefs$assignment_coefs
	)
	max_row_probs <- apply(probs, 1, max)
	expect_gt(mean(max_row_probs), 0.85)
})

test_that("interactions-augmented multinomial DGP injects propensity nonlinearity (#191)", {
	skip_on_cran()
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "multinomial",
		assignment_strength = 2.0,
		assignment_interactions = list(c(1L, 2L)),
		assignment_interaction_strength = 2.0,
		seed = 42
	)
	sim <- suppressWarnings(simulateData(
		coefs,
		N = 5000,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 42
	))
	pdata <- sim$pdata
	first_period <- min(pdata$time)
	first_rows <- pdata[pdata$time == first_period, ]
	cohort_by_unit <- tapply(
		pdata$treatment,
		pdata$unit,
		function(v) {
			treated_inds <- which(v == 1)
			if (length(treated_inds) == 0L) {
				0L
			} else {
				as.integer(min(treated_inds))
			}
		}
	)
	X1 <- first_rows$cov1
	X2 <- first_rows$cov2
	cohort_aligned <- cohort_by_unit[as.character(first_rows$unit)]

	# Summed one-vs-rest binomial deviance across cohorts.
	linear_dev <- 0
	augmented_dev <- 0
	cohort_levels <- unique(cohort_aligned)
	treated_levels <- sort(cohort_levels[cohort_levels > 0L])
	for (g in treated_levels) {
		y <- as.integer(cohort_aligned == g)
		df_g <- data.frame(y = y, cov1 = X1, cov2 = X2)
		fit_lin <- suppressWarnings(stats::glm(
			y ~ cov1 + cov2,
			data = df_g,
			family = stats::binomial()
		))
		fit_aug <- suppressWarnings(stats::glm(
			y ~ cov1 + cov2 + I(cov1 * cov2),
			data = df_g,
			family = stats::binomial()
		))
		linear_dev <- linear_dev + fit_lin$deviance
		augmented_dev <- augmented_dev + fit_aug$deviance
	}
	# Threshold 500 separates interaction-augmented from linear at seed = 42.
	expect_gt(linear_dev - augmented_dev, 500)
})

test_that("getTes() accounts for interactions in MC integration (#191)", {
	skip_on_cran()
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "multinomial",
		assignment_strength = 2.0,
		assignment_interactions = list(c(1L, 2L)),
		assignment_interaction_strength = 2.0,
		seed = 42
	)
	tes <- getTes(coefs)
	set.seed(99L)
	X_ref <- matrix(rnorm(50000 * 2), nrow = 50000, ncol = 2)
	probs_ref <- fetwfe:::.compute_cohort_prob_matrix(
		X_ref,
		coefs$assignment_coefs
	)
	expected_ref <- colMeans(probs_ref)
	treated_probs_ref <- expected_ref[2:4]
	cohort_weights_ref <- as.numeric(
		treated_probs_ref / sum(treated_probs_ref)
	)
	att_ref <- sum(cohort_weights_ref * tes$actual_cohort_tes)
	expect_equal(tes$att_true, att_ref, tolerance = 0.02)
	expect_equal(
		tes$cohort_weights,
		cohort_weights_ref,
		tolerance = 0.02
	)
})

# Marginal uniformity (0.015 catches un-augmented cutpoints) + baseline diff.
test_that("ordered DGP with interactions preserves marginal uniformity + baseline contrast (#191)", {
	skip_on_cran()
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "ordered",
		assignment_strength = 2.0,
		assignment_interactions = list(c(1L, 2L)),
		assignment_interaction_strength = 2.0,
		seed = 42
	)
	sim_ord <- suppressWarnings(simulateData(
		coefs,
		N = 10000,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 42
	))
	empirical_probs <- sim_ord$assignments / sum(sim_ord$assignments)
	max_dev <- max(abs(as.numeric(empirical_probs) - 1 / 4))
	expect_lt(max_dev, 0.015)

	# Baseline without interactions: catches silent drop of interactions (diff == 0).
	coefs_baseline <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "ordered",
		assignment_strength = 2.0,
		seed = 42
	)
	sim_ord_baseline <- suppressWarnings(simulateData(
		coefs_baseline,
		N = 10000,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 42
	))
	diff_means <- mean(abs(
		as.numeric(sim_ord$assignments) -
			as.numeric(sim_ord_baseline$assignments)
	))
	expect_gt(diff_means, 5)
})

test_that("assignment_interactions canonicalizes + dedupes pairs (#191)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "multinomial",
		assignment_interactions = list(c(2, 1), c(1, 2)),
		seed = 42
	)
	expect_identical(
		coefs$assignment_coefs$interactions,
		list(c(1L, 2L))
	)

	coefs_quad <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		assignment_type = "multinomial",
		assignment_interactions = list(c(1, 1)),
		seed = 42
	)
	expect_identical(
		coefs_quad$assignment_coefs$interactions,
		list(c(1L, 1L))
	)

	expect_error(
		genCoefs(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			assignment_type = "multinomial",
			assignment_interactions = list(c(0, 1))
		),
		regexp = "outside \\[1, d"
	)
	expect_error(
		genCoefs(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			assignment_type = "multinomial",
			assignment_interactions = list(c(3, 1))
		),
		regexp = "outside \\[1, d"
	)

	expect_message(
		genCoefs(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			assignment_type = "multinomial",
			assignment_interactions = list(c(2, 1), c(1, 2)),
			verbose = TRUE,
			seed = 42
		),
		regexp = "Deduplicated 1 assignment_interactions pair"
	)

	expect_silent(
		genCoefs(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			assignment_type = "multinomial",
			assignment_interactions = list(c(2, 1), c(1, 2)),
			verbose = FALSE,
			seed = 42
		)
	)
})

test_that("v1.14.0 FETWFE_coefs round-trips through simulateData + getTes (#191)", {
	R <- 3L
	T <- 5L
	d <- 2L

	template <- genCoefs(
		G = R,
		T = T,
		d = d,
		density = 0.5,
		eff_size = 2,
		assignment_type = "multinomial",
		assignment_strength = 1.0,
		seed = 42
	)
	mock <- list(
		beta = template$beta,
		theta = template$theta,
		G = R,
		T = T,
		d = d,
		seed = 42L,
		assignment_type = "multinomial",
		assignment_strength = 1.0,
		# Legacy v1.14.0 shape without interaction slots.
		assignment_coefs = list(
			type = "multinomial",
			strength = 1.0,
			coefs = template$assignment_coefs$coefs
		)
	)
	class(mock) <- "FETWFE_coefs"

	sim <- expect_no_error(
		suppressWarnings(simulateData(
			mock,
			N = 100,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 42L
		))
	)
	tes <- expect_no_error(getTes(mock))
	expect_true(is.finite(tes$att_true))
	expect_equal(length(tes$actual_cohort_tes), R)
})
