library(testthat)
library(fetwfe)

# Public etwfe() reachability of getGramInv()'s singular-Gram degrade:
# near-collinearity at 1e-6 passes lm.fit() (1e-7) but fails getGramInv().
# Backstop for R/result_assembly.R's note that getGramInv() catches singular designs.

.singular_gram_panel <- function(near_dup) {
	set.seed(3)
	N <- 40L
	T <- 5L
	cohorts <- sample(c(0, 3, 4, 5), N, replace = TRUE)
	df <- expand.grid(t = seq_len(T), id = seq_len(N))
	df$cohort <- cohorts[df$id]
	df$id <- as.character(df$id)
	df$changed <- as.integer(df$cohort > 0 & df$t >= df$cohort)
	df$x1 <- stats::rnorm(nrow(df))
	# Near-collinear, NOT lm()-aliased at near_dup = 1e-6.
	df$x2 <- df$x1 + near_dup * stats::rnorm(nrow(df))
	df$y <- 0.5 * df$x1 + 0.3 * df$changed + stats::rnorm(nrow(df), sd = 0.4)
	df
}

test_that("a public etwfe() fit reaches the fit-time singular-Gram degrade (#400)", {
	# BLAS/LAPACK-dependent eigenvalue margin between lm.fit() and getGramInv().
	skip_on_cran()
	skip_if_not_installed("lme4")

	df <- .singular_gram_panel(1e-6)

	expect_warning(
		fit <- etwfe(
			pdata = df,
			time_var = "t",
			unit_var = "id",
			treatment = "changed",
			covs = c("x1", "x2"),
			response = "y",
			se_type = "cluster"
		),
		"not invertible"
	)

	expect_false(fit$calc_ses)
	expect_true(is.na(fit$att_se))
	expect_true(is.finite(fit$att_hat))
})

test_that("tighter collinearity is intercepted by the #395 rank gate instead (#400)", {
	# BLAS/LAPACK-dependent boundary between lm.fit() and getGramInv().
	skip_on_cran()
	skip_if_not_installed("lme4")

	df <- .singular_gram_panel(1e-8)

	expect_error(
		etwfe(
			pdata = df,
			time_var = "t",
			unit_var = "id",
			treatment = "changed",
			covs = c("x1", "x2"),
			response = "y",
			se_type = "cluster"
		),
		# Matches R/etwfe_core.R's anyNA(beta_hat_slopes) stop, not
		# .check_cohort_rank_for_ols().
		regexp = "rank-deficient.*aliased columns receive NA estimates"
	)
})
