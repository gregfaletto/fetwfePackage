library(testthat)
library(fetwfe)

# Defense-in-depth hardening tests on edge inputs.

test_that("getBetaBIC() warns and floors when a lambda interpolates (mse ~ 0) (#403)", {
	N <- 10L
	T <- 2L
	p <- 3L
	set.seed(403)
	X_mod <- matrix(stats::rnorm(N * T * p), nrow = N * T, ncol = p)
	beta_true <- c(1.5, -0.5, 2)
	y <- as.numeric(X_mod %*% beta_true)
	# Col 1 interpolates (eta = 0, beta_true); col 2 is the null model.
	fit <- list(beta = cbind(c(0, beta_true), c(mean(y), 0, 0, 0)))
	expect_warning(
		getBetaBIC(
			fit,
			N = N,
			T = T,
			p = p,
			X_mod = X_mod,
			y = y,
			scale_center = rep(0, p),
			scale_scale = rep(1, p)
		),
		"interpolates"
	)
})

# Relative var(y) floor keeps BIC invariant under rescaling (1e-10 drops every
# mse_hat below an absolute .Machine$double.eps floor).
test_that("getBetaBIC() lambda selection is invariant to rescaling y (#403)", {
	N <- 10L
	T <- 2L
	p <- 3L
	set.seed(4031)
	X_mod <- matrix(stats::rnorm(N * T * p), nrow = N * T, ncol = p)
	beta_true <- c(1.5, -0.5, 2)
	y <- as.numeric(X_mod %*% beta_true) + stats::rnorm(N * T)
	fit <- list(beta = cbind(c(0, beta_true), c(mean(y), 0, 0, 0)))

	call_bic <- function(fit, y) {
		getBetaBIC(
			fit,
			N = N,
			T = T,
			p = p,
			X_mod = X_mod,
			y = y,
			scale_center = rep(0, p),
			scale_scale = rep(1, p)
		)
	}

	scale_c <- 1e-10
	fit_scaled <- list(beta = fit$beta * scale_c)

	res <- expect_silent(call_bic(fit, y))
	res_scaled <- expect_silent(call_bic(fit_scaled, y * scale_c))

	expect_identical(res_scaled$lambda_star_ind, res$lambda_star_ind)
	expect_identical(
		res_scaled$lambda_star_model_size,
		res$lambda_star_model_size
	)
})

# Tightness check: R^2 ~ 1 - 1e-9 must stay above the floor and not warn.
test_that("getBetaBIC() floor does not fire on a near-deterministic fit (#403)", {
	N <- 10L
	T <- 2L
	p <- 3L
	set.seed(4033)
	X_mod <- matrix(stats::rnorm(N * T * p), nrow = N * T, ncol = p)
	beta_true <- c(1.5, -0.5, 2)
	signal <- as.numeric(X_mod %*% beta_true)
	resid_sd <- sqrt(1e-9 * mean((signal - mean(signal))^2))
	y <- signal + resid_sd * stats::rnorm(N * T)
	fit <- list(beta = cbind(c(0, beta_true), c(mean(y), 0, 0, 0)))

	res <- expect_silent(
		getBetaBIC(
			fit,
			N = N,
			T = T,
			p = p,
			X_mod = X_mod,
			y = y,
			scale_center = rep(0, p),
			scale_scale = rep(1, p)
		)
	)
	expect_identical(res$lambda_star_ind, 1L)
	expect_identical(res$lambda_star_model_size, 3L)
})

test_that("getBetaBIC() floor survives a degenerate var(y) (#403)", {
	N <- 10L
	T <- 2L
	p <- 2L
	set.seed(4032)
	X_mod <- matrix(stats::rnorm(N * T * p), nrow = N * T, ncol = p)

	call_bic <- function(fit, y) {
		getBetaBIC(
			fit,
			N = N,
			T = T,
			p = p,
			X_mod = X_mod,
			y = y,
			scale_center = rep(0, p),
			scale_scale = rep(1, p)
		)
	}

	# (a) var(y) == 0 falls back to .Machine$double.xmin so BIC stays finite.
	y_const <- rep(4.2, N * T)
	fit_const <- list(
		beta = cbind(c(0, 0, 0), c(0, 1, 0))
	)
	expect_warning(res_const <- call_bic(fit_const, y_const), "interpolates")
	expect_true(all(is.finite(res_const$theta_hat)))
	expect_identical(res_const$lambda_star_ind, 1L)
	# Column 1 has MSE exactly 0; column 2 has 0 < MSE < .Machine$double.xmin
	# and fewer features. The floor ties them, so column 2 wins; without it,
	# log(0) = -Inf makes column 1 win (#596). y = 0, so that residuals of
	# order 1e-160 are not lost to rounding.
	fit_tiny <- list(
		beta = cbind(c(0, 1e-300, 1e-300), c(0, 1e-160, 0))
	)
	expect_warning(res_tiny <- call_bic(fit_tiny, 0 * y_const), "interpolates")
	expect_identical(res_tiny$lambda_star_ind, 2L)

	# (b) var(y) == Inf must not floor distinct finite MSEs alike.
	y_huge <- 1e155 * X_mod[, 1]
	fit_huge <- list(
		beta = cbind(
			c(0, 1e155 - 1e152, 0),
			c(0, 1e155 - 1e151, 1e-300)
		)
	)
	expect_true(is.infinite(mean((y_huge - mean(y_huge))^2)))
	res_huge <- expect_silent(call_bic(fit_huge, y_huge))
	expect_identical(res_huge$lambda_star_ind, 2L)
	expect_identical(res_huge$lambda_star_model_size, 2L)
})

test_that("getGramInv() returns a matrix (not a scalar) with one selected treatment feature (#403)", {
	N <- 40L
	T <- 2L
	set.seed(403)
	X_final <- matrix(stats::rnorm(N * T * 3), nrow = N * T, ncol = 3)
	res <- getGramInv(
		N = N,
		T = T,
		X_final = X_final,
		treat_inds = 1L,
		num_treats = 1L,
		calc_ses = TRUE
	)
	expect_true(res$calc_ses)
	expect_true(is.matrix(res$gram_inv))
	expect_identical(dim(res$gram_inv), c(1L, 1L))
})

test_that(".build_regression_if() routes a singular centered Gram to an actionable error (#403)", {
	N <- 20L
	T <- 2L
	n <- N * T
	set.seed(403)
	z <- stats::rnorm(n)
	X_sel <- cbind(z, 1, stats::rnorm(n))
	y <- stats::rnorm(n)
	Psi_full <- matrix(stats::rnorm(3 * 2), nrow = 3, ncol = 2)
	expect_error(
		.build_regression_if(
			X_sel = X_sel,
			y = y,
			N = N,
			T = T,
			Psi_full = Psi_full
		),
		"not invertible"
	)
	# Underlying solve() error text must be preserved.
	msg <- tryCatch(
		.build_regression_if(
			X_sel = X_sel,
			y = y,
			N = N,
			T = T,
			Psi_full = Psi_full
		),
		error = conditionMessage
	)
	expect_match(msg, "Original error: ", fixed = TRUE)
	expect_match(msg, "singular")

	# Dimension mismatch in Psi_full also raises through solve() (full-rank X_ok).
	X_ok <- matrix(stats::rnorm(n * 3), nrow = n, ncol = 3)
	expect_gt(rcond(crossprod(scale(X_ok, TRUE, FALSE)) / n), 1e-6)
	msg_dim <- tryCatch(
		.build_regression_if(
			X_sel = X_ok,
			y = y,
			N = N,
			T = T,
			Psi_full = matrix(1, nrow = 2, ncol = 1)
		),
		error = conditionMessage
	)
	expect_match(msg_dim, "not invertible")
	expect_match(msg_dim, "must be compatible with", fixed = TRUE)
})

test_that(".build_propensity_if() rejects non-integral N * cohort_probs (#403)", {
	G <- 3L
	N <- 100L
	T <- 5L
	K <- 2L
	set.seed(403)
	A <- matrix(stats::rnorm(G * K), nrow = G, ncol = K)
	# Non-integral N * pi_hat (23.4) triggers the integrality guard.
	bad <- c(0.234, 0.3, 0.4)
	expect_error(
		.build_propensity_if(
			cohort_probs_overall = bad,
			G = G,
			N = N,
			T = T,
			A = A
		),
		"could not recover integer cohort counts"
	)
	good <- c(0.2, 0.3, 0.4)
	expect_error(
		.build_propensity_if(
			cohort_probs_overall = good,
			G = G,
			N = N,
			T = T,
			A = A
		),
		NA
	)
	n_g_real <- c(19L, 27L, 24L)
	N_real <- 90L
	expect_error(
		.build_propensity_if(
			cohort_probs_overall = n_g_real / N_real,
			G = G,
			N = N_real,
			T = T,
			A = A
		),
		NA
	)
	expect_error(
		.build_propensity_if(
			cohort_probs_overall = bad,
			G = G,
			N = N,
			T = T,
			A = A,
			caller = "debiasedATT()"
		),
		"^debiasedATT\\(\\): could not recover integer cohort counts"
	)
})

# An uncapped sqrt(eps) * N would reach 0.5 above N = 2^25; 0.25 caps it.
test_that(".build_propensity_if() count guard survives a large N (#403)", {
	G <- 3L
	N <- 34000000L
	expect_gt(N, 2^25)
	T <- 5L
	A <- matrix(c(1, -1, 0.5), nrow = G, ncol = 1L)
	bad <- c(0.23456781, 0.3, 0.4)
	expect_false(isTRUE(all.equal(N * bad[1], round(N * bad[1]))))
	expect_gt(abs(N * bad[1] - round(N * bad[1])), 0.25)
	expect_error(
		.build_propensity_if(
			cohort_probs_overall = bad,
			G = G,
			N = N,
			T = T,
			A = A
		),
		"could not recover integer cohort counts"
	)
	# Non-zero float round-trip error (4099 * (4065 / 4099) != 4065) must pass.
	N_rt <- 4099L
	pi_rt <- 4065L / N_rt
	expect_gt(abs(N_rt * pi_rt - round(N_rt * pi_rt)), 0)
	F_pi <- .build_propensity_if(
		cohort_probs_overall = pi_rt,
		G = 1L,
		N = N_rt,
		T = T,
		A = matrix(1, nrow = 1L, ncol = 1L)
	)
	expect_identical(dim(F_pi), c(N_rt, 1L))
})

test_that("augment() does not require the unused covs slot (#403)", {
	cf <- genCoefs(G = 3, T = 4, d = 0, density = 0.5, eff_size = 2, seed = 403)
	sim <- simulateData(
		cf,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 403
	)
	fit <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		verbose = FALSE
	)
	# Keep the covs slot present with NULL value via [<- (not $<-).
	fit["covs"] <- list(NULL)
	stopifnot(is.null(fit$covs), "covs" %in% names(fit))
	au <- augment(fit, data = sim$pdata)
	expect_s3_class(au, "data.frame")
	expect_true(all(c(".fitted", ".resid") %in% names(au)))
})

test_that(".expected_cohort_probs() does not touch the RNG on an invalid distribution (#403)", {
	assignment_coefs <- matrix(0, nrow = 3, ncol = 4)
	set.seed(999)
	before <- .Random.seed
	expect_error(
		.expected_cohort_probs(
			assignment_coefs = assignment_coefs,
			d = 2L,
			distribution = "not_a_distribution",
			seed = 1L
		)
	)
	expect_identical(.Random.seed, before)
})
