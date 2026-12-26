# estOmegaSqrtInv() REML variance recovery and closed-form Omega^(-1/2)
# equivalence against expm::sqrtm(solve(Omega)).
# Direct fetwfe() calls (not fetwfeWithSimulatedData()) keep REML in the path.

test_that("estOmegaSqrtInv recovers sig_eps_sq and sig_eps_c_sq via REML", {
	testthat::skip_if_not_installed("lme4")
	set.seed(20260515)
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 20260515
	)
	sim <- simulateData(
		coefs,
		N = 200,
		sig_eps_sq = 1,
		sig_eps_c_sq = 2,
		seed = 20260515
	)

	res <- fetwfe:::estOmegaSqrtInv(
		y = sim$y,
		X_ints = sim$X,
		N = sim$N,
		T = sim$T,
		p = sim$p
	)

	# Factor-of-2 bound allows finite-sample REML noise.
	expect_lt(abs(log(res$sig_eps_sq / 1)), log(2))
	expect_lt(abs(log(res$sig_eps_c_sq / 2)), log(2))
})

test_that("fetwfe() invokes the REML estimator when sig values are NA", {
	testthat::skip_if_not_installed("lme4")
	set.seed(20260516)
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 20260516
	)
	sim <- simulateData(
		coefs,
		N = 200,
		sig_eps_sq = 1,
		sig_eps_c_sq = 2,
		seed = 20260516
	)
	res <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		# Leave sig_eps_sq / sig_eps_c_sq at NA defaults so REML runs.
		verbose = FALSE
	)
	expect_gt(res$sig_eps_c_sq, 0.1)
	expect_lt(res$sig_eps_c_sq, 10)
})

test_that("fetwfe() names lme4 and the alternative when lme4 is missing", {
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	sim <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 2,
		seed = 1
	)

	with_missing_package(
		"lme4",
		err <- expect_error(fetwfe(
			pdata = sim$pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			response = sim$response,
			covs = sim$covs
		))
	)
	expect_identical(
		conditionMessage(err),
		paste0(
			"Variance-component estimation requires the 'lme4' package. ",
			"Install it via install.packages('lme4'), or supply ",
			"`sig_eps_sq` and `sig_eps_c_sq` directly to the estimator."
		)
	)
})

test_that("closed-form Omega^(-1/2) matches expm::sqrtm(solve(Omega))", {
	testthat::skip_if_not_installed("expm")

	closed_form_omega_sqrt_inv <- function(sig_eps_sq, sig_eps_c_sq, T) {
		J_over_T <- matrix(1 / T, nrow = T, ncol = T)
		(1 / sqrt(sig_eps_sq)) *
			(diag(T) - J_over_T) +
			(1 / sqrt(sig_eps_sq + T * sig_eps_c_sq)) * J_over_T
	}

	# Includes sig_eps_c_sq = 0 where the two eigenvalues of Omega coincide.
	set.seed(20260519)
	cases <- list(
		list(sig_eps_sq = 1.0, sig_eps_c_sq = 0.0, T = 3L),
		list(sig_eps_sq = 1.5, sig_eps_c_sq = 0.7, T = 6L),
		list(sig_eps_sq = 0.5, sig_eps_c_sq = 2.0, T = 10L),
		list(sig_eps_sq = 3.7, sig_eps_c_sq = 0.01, T = 8L),
		list(sig_eps_sq = 0.05, sig_eps_c_sq = 5.0, T = 4L)
	)

	for (case in cases) {
		Omega <- diag(rep(case$sig_eps_sq, case$T)) +
			matrix(case$sig_eps_c_sq, case$T, case$T)
		expm_ref <- expm::sqrtm(solve(Omega))
		closed <- closed_form_omega_sqrt_inv(
			case$sig_eps_sq,
			case$sig_eps_c_sq,
			case$T
		)
		expect_equal(closed, expm_ref, tolerance = 1e-10)
	}
})

test_that("end-to-end fetwfe outputs unchanged with closed-form Omega^(-1/2)", {
	testthat::skip_if_not_installed("expm")

	set.seed(20260519)
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 20260519
	)
	sim <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 1.0,
		sig_eps_c_sq = 0.5,
		seed = 20260519
	)

	live <- fetwfe:::.estimate_variance_and_gls(
		y = sim$y,
		X_ints = sim$X,
		X_mod = sim$X,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		N = sim$N,
		T = sim$T,
		p = sim$p,
		verbose = FALSE
	)

	Omega_ref <- diag(rep(sim$sig_eps_sq, sim$T)) +
		matrix(sim$sig_eps_c_sq, sim$T, sim$T)
	Omega_sqrt_inv_ref <- expm::sqrtm(solve(Omega_ref))
	y_gls_ref <- kronecker(
		diag(sim$N),
		sqrt(sim$sig_eps_sq) * Omega_sqrt_inv_ref
	) %*%
		sim$y
	X_gls_ref <- kronecker(
		diag(sim$N),
		sqrt(sim$sig_eps_sq) * Omega_sqrt_inv_ref
	) %*%
		sim$X

	expect_equal(live$y_gls, y_gls_ref, tolerance = 1e-10)
	expect_equal(live$X_gls, X_gls_ref, tolerance = 1e-10)
})
