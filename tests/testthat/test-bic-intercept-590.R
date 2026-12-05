# Tests for issue #590: un-whitened intercept scoring in getBetaBIC().
#
# Checks that getBetaBIC() evaluates each candidate lambda with the un-whitened
# intercept on (y, X_mod) while preserving the .untransform_scaled_theta()
# return contract, selects the true un-whitened BIC argmin under compound-
# symmetric GLS whitening, matches an independent un-whitened BIC calculation
# end to end in fetwfe() and betwfe(), and coincides with the whitened-intercept
# formula when gls = FALSE or sig_eps_c_sq = 0 (non-ridge).

.indep_unwhitened_bic_590 <- function(fit, X_mod, y, scale_scale, N, T) {
	beta_hat <- fit$beta[-1L, , drop = FALSE] / scale_scale
	eta_hat <- colMeans(y - X_mod %*% beta_hat)
	resid <- y - sweep(X_mod %*% beta_hat, 2L, eta_hat, "+")
	mse <- colMeans(resid^2)
	model_sizes <- as.integer(colSums(fit$beta[-1L, , drop = FALSE] != 0))
	nt <- as.numeric(N) * as.numeric(T)
	var_y <- mean((y - mean(y))^2)
	mse_floor <- max(.Machine$double.eps * var_y, .Machine$double.xmin)
	if (!is.finite(mse_floor)) {
		mse_floor <- .Machine$double.xmin
	}
	bics <- nt * log(pmax(mse, mse_floor)) + model_sizes * log(nt)
	min_inds <- which(bics == min(bics))
	if (length(min_inds) > 1L) {
		min_sizes <- model_sizes[min_inds]
		min_inds <- min_inds[which(min_sizes == min(min_sizes))[1L]]
	}
	list(
		ind = min_inds,
		model_size = model_sizes[min_inds],
		beta_hat = beta_hat[, min_inds]
	)
}

test_that("getBetaBIC() scores un-whitened intercept at every lambda and preserves return contract (#590)", {
	N <- 40L
	T <- 5L
	p <- 4L
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	# Compound-symmetric whitening: sigma * Omega^{-1/2} 1 = c * 1, c = sqrt(5/30).
	omega <- sig_eps_sq * diag(T) + sig_eps_c_sq * matrix(1, nrow = T, ncol = T)
	eig <- eigen(omega, symmetric = TRUE)
	omega_sqrt_inv <- eig$vectors %*%
		diag(1 / sqrt(eig$values), nrow = T) %*%
		t(eig$vectors)
	g_n <- sqrt(sig_eps_sq) * kronecker(diag(N), omega_sqrt_inv)

	set.seed(5901L)
	X_mod <- matrix(
		stats::rnorm(N * T * p, mean = 2),
		nrow = N * T,
		ncol = p
	)
	colnames(X_mod) <- paste0("x", seq_len(p))
	beta_true <- c(1.5, -1.0, 0.8, 0)
	y <- 3 + as.vector(X_mod %*% beta_true) + stats::rnorm(N * T, sd = 0.5)
	y <- y - mean(y)

	X_final <- g_n %*% X_mod
	y_final <- as.vector(g_n %*% y)
	X_final_scaled <- fetwfe:::my_scale(X_final)
	scale_center <- attr(X_final_scaled, "scaled:center")
	scale_scale <- attr(X_final_scaled, "scaled:scale")

	fit <- grpreg::gBridge(X = X_final_scaled, y = y_final, gamma = 0.5)

	orig_sse <- fetwfe:::sse_bridge
	captured <- new.env(parent = emptyenv())
	res <- testthat::with_mocked_bindings(
		sse_bridge = function(eta_hat, beta_hat, y, X_mod, N, T) {
			captured$eta_hat <- eta_hat
			captured$beta_hat <- beta_hat
			orig_sse(
				eta_hat = eta_hat,
				beta_hat = beta_hat,
				y = y,
				X_mod = X_mod,
				N = N,
				T = T
			)
		},
		.package = "fetwfe",
		fetwfe:::getBetaBIC(
			fit = fit,
			N = N,
			T = T,
			p = p,
			X_mod = X_mod,
			y = y,
			scale_center = scale_center,
			scale_scale = scale_scale
		)
	)

	expected_colmeans <- colMeans(y - X_mod %*% captured$beta_hat)
	expected_crossprod <- mean(y) -
		as.vector(crossprod(colMeans(X_mod), captured$beta_hat))
	expect_equal(
		unname(captured$eta_hat),
		unname(expected_colmeans),
		tolerance = 1e-10
	)
	expect_equal(
		unname(captured$eta_hat),
		unname(expected_crossprod),
		tolerance = 1e-10
	)

	# Return contract: theta_hat keeps the whitened back-transformed intercept.
	j <- res$lambda_star_ind
	slopes_j <- fit$beta[-1L, j] / scale_scale
	indep_theta <- stats::setNames(
		c(fit$beta[1L, j] - sum(scale_center * slopes_j), slopes_j),
		rownames(fit$beta)
	)
	expect_equal(res$theta_hat, indep_theta, tolerance = 1e-12)
	# Non-vacuity: shifted X_mod separates whitened theta_hat[1] from un-whitened eta_hat[j].
	expect_gt(abs(unname(res$theta_hat[1L]) - unname(captured$eta_hat[j])), 0.5)
})

test_that("getBetaBIC() selects true BIC argmin under strong GLS whitening (#590)", {
	N <- 50L
	T <- 4L
	p <- 2L
	c_whitening <- 0.4

	set.seed(5902L)
	X_mod <- cbind(
		x1 = stats::rnorm(N * T, mean = 3, sd = 1),
		x2 = stats::rnorm(N * T, mean = 2, sd = 1)
	)
	y_raw <- as.vector(X_mod %*% c(1.0, 0)) + stats::rnorm(N * T, sd = 0.5)
	y <- y_raw - mean(y_raw)

	scale_center <- c_whitening * colMeans(X_mod)
	scale_scale <- rep(1, p)
	# Column 1 is the true non-null slope; column 2 is the null model.
	# With y centered, eta_s = c * mean(y) = 0 for both lambdas.
	fit <- list(
		beta = cbind(
			"lam1" = c("(Intercept)" = 0, x1 = 1.0, x2 = 0),
			"lam2" = c("(Intercept)" = 0, x1 = 0, x2 = 0)
		),
		lambda = c(0.1, 1.0)
	)

	res <- fetwfe:::getBetaBIC(
		fit = fit,
		N = N,
		T = T,
		p = p,
		X_mod = X_mod,
		y = y,
		scale_center = scale_center,
		scale_scale = scale_scale
	)
	expect_identical(unname(res$lambda_star_ind), 1L)
	expect_identical(unname(res$lambda_star_model_size), 1L)
})

test_that("fetwfe() and betwfe() GLS BIC match independent un-whitened BIC (#590)", {
	sig_eps_sq <- 5
	sig_eps_c_sq <- 5
	q <- 0.5
	resp_scale <- sqrt(sig_eps_sq)
	lambda_unit <- resp_scale^(2 - q)

	sim_coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 5903L
	)
	sim <- simulateData(
		sim_coefs,
		N = 120,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		seed = 5903L
	)
	pdata <- sim$pdata
	for (cov_nm in sim$covs) {
		pdata[[cov_nm]] <- pdata[[cov_nm]] + 3
	}

	orig_bic <- fetwfe:::getBetaBIC
	run_with_spy <- function(expr) {
		cap <- new.env(parent = emptyenv())
		res <- testthat::with_mocked_bindings(
			getBetaBIC = function(
				fit,
				N,
				T,
				p,
				X_mod,
				y,
				scale_center,
				scale_scale
			) {
				cap$fit <- fit
				cap$N <- N
				cap$T <- T
				cap$X_mod <- X_mod
				cap$y <- y
				cap$scale_center <- scale_center
				cap$scale_scale <- scale_scale
				orig_bic(
					fit = fit,
					N = N,
					T = T,
					p = p,
					X_mod = X_mod,
					y = y,
					scale_center = scale_center,
					scale_scale = scale_scale
				)
			},
			.package = "fetwfe",
			expr
		)
		list(res = res, cap = cap)
	}

	out_fe <- run_with_spy(fetwfe(
		pdata = pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		q = q,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		lambda_selection = "bic"
	))
	indep_fe <- .indep_unwhitened_bic_590(
		out_fe$cap$fit,
		out_fe$cap$X_mod,
		out_fe$cap$y,
		out_fe$cap$scale_scale,
		out_fe$cap$N,
		out_fe$cap$T
	)
	expect_equal(
		out_fe$res$lambda_star,
		out_fe$cap$fit$lambda[indep_fe$ind] * lambda_unit,
		tolerance = 1e-8
	)
	expect_identical(out_fe$res$lambda_star_model_size, indep_fe$model_size)
	expect_equal(
		unname(out_fe$res$internal$theta_hat[-1L]),
		unname(indep_fe$beta_hat * resp_scale),
		tolerance = 1e-8
	)

	out_be <- run_with_spy(betwfe(
		pdata = pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		q = q,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		lambda_selection = "bic"
	))
	indep_be <- .indep_unwhitened_bic_590(
		out_be$cap$fit,
		out_be$cap$X_mod,
		out_be$cap$y,
		out_be$cap$scale_scale,
		out_be$cap$N,
		out_be$cap$T
	)
	expect_equal(
		out_be$res$lambda_star,
		out_be$cap$fit$lambda[indep_be$ind] * lambda_unit,
		tolerance = 1e-8
	)
	expect_identical(out_be$res$lambda_star_model_size, indep_be$model_size)
	expect_equal(
		unname(out_be$res$beta_hat),
		unname(indep_be$beta_hat * resp_scale),
		tolerance = 1e-8
	)

	out_fe_ridge <- run_with_spy(fetwfe(
		pdata = pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		q = q,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		add_ridge = TRUE,
		lambda_selection = "bic"
	))
	indep_fe_ridge <- .indep_unwhitened_bic_590(
		out_fe_ridge$cap$fit,
		out_fe_ridge$cap$X_mod,
		out_fe_ridge$cap$y,
		out_fe_ridge$cap$scale_scale,
		out_fe_ridge$cap$N,
		out_fe_ridge$cap$T
	)
	expect_equal(
		out_fe_ridge$res$lambda_star,
		out_fe_ridge$cap$fit$lambda[indep_fe_ridge$ind] * lambda_unit,
		tolerance = 1e-8
	)
	expect_identical(
		out_fe_ridge$res$lambda_star_model_size,
		indep_fe_ridge$model_size
	)
	expect_equal(
		unname(out_fe_ridge$res$internal$theta_hat[-1L]),
		unname(indep_fe_ridge$beta_hat * resp_scale),
		tolerance = 1e-8
	)

	c_whiten <- sqrt(sig_eps_sq / (sig_eps_sq + 5 * sig_eps_c_sq))
	for (cap in list(out_fe$cap, out_be$cap, out_fe_ridge$cap)) {
		expect_equal(
			unname(c_whiten * colMeans(cap$X_mod)),
			unname(cap$scale_center),
			tolerance = 1e-10
		)
	}
})

test_that("gls = FALSE and sig_eps_c_sq = 0 non-ridge BIC coincide with whitened intercept (#590)", {
	sim_coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 5904L
	)
	sim <- simulateData(
		sim_coefs,
		N = 100,
		sig_eps_sq = 2,
		sig_eps_c_sq = 0,
		seed = 5904L
	)
	pdata <- sim$pdata
	for (cov_nm in sim$covs) {
		pdata[[cov_nm]] <- pdata[[cov_nm]] + 3
	}

	orig_bic <- fetwfe:::getBetaBIC
	orig_sse <- fetwfe:::sse_bridge

	run_with_spies <- function(expr) {
		cap <- new.env(parent = emptyenv())
		res <- testthat::with_mocked_bindings(
			getBetaBIC = function(
				fit,
				N,
				T,
				p,
				X_mod,
				y,
				scale_center,
				scale_scale
			) {
				cap$fit <- fit
				cap$N <- N
				cap$T <- T
				cap$X_mod <- X_mod
				cap$y <- y
				cap$scale_center <- scale_center
				cap$scale_scale <- scale_scale
				orig_bic(
					fit = fit,
					N = N,
					T = T,
					p = p,
					X_mod = X_mod,
					y = y,
					scale_center = scale_center,
					scale_scale = scale_scale
				)
			},
			sse_bridge = function(eta_hat, beta_hat, y, X_mod, N, T) {
				cap$eta_hat <- eta_hat
				cap$beta_hat <- beta_hat
				orig_sse(
					eta_hat = eta_hat,
					beta_hat = beta_hat,
					y = y,
					X_mod = X_mod,
					N = N,
					T = T
				)
			},
			.package = "fetwfe",
			expr
		)
		list(res = res, cap = cap)
	}

	# fetwfe with gls = FALSE (c = 1; resp_scale = 1 under #490)
	out_ols <- run_with_spies(fetwfe(
		pdata = pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		gls = FALSE,
		lambda_selection = "bic"
	))
	eta_whitened_ols <- out_ols$cap$fit$beta[1L, ] -
		colSums(out_ols$cap$scale_center * out_ols$cap$beta_hat)
	expect_equal(
		unname(out_ols$cap$eta_hat),
		unname(eta_whitened_ols),
		tolerance = 1e-10
	)
	indep_ols <- .indep_unwhitened_bic_590(
		out_ols$cap$fit,
		out_ols$cap$X_mod,
		out_ols$cap$y,
		out_ols$cap$scale_scale,
		out_ols$cap$N,
		out_ols$cap$T
	)
	expect_equal(
		out_ols$res$lambda_star,
		out_ols$cap$fit$lambda[indep_ols$ind],
		tolerance = 1e-8
	)
	expect_identical(out_ols$res$lambda_star_model_size, indep_ols$model_size)

	# betwfe with sig_eps_c_sq = 0, add_ridge = FALSE (c = 1)
	sig_eps_sq <- 2
	lambda_unit <- sqrt(sig_eps_sq)^(2 - 0.5)
	out_be0 <- run_with_spies(betwfe(
		pdata = pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = 0,
		lambda_selection = "bic"
	))
	eta_whitened_be0 <- out_be0$cap$fit$beta[1L, ] -
		colSums(out_be0$cap$scale_center * out_be0$cap$beta_hat)
	expect_equal(
		unname(out_be0$cap$eta_hat),
		unname(eta_whitened_be0),
		tolerance = 1e-10
	)
	indep_be0 <- .indep_unwhitened_bic_590(
		out_be0$cap$fit,
		out_be0$cap$X_mod,
		out_be0$cap$y,
		out_be0$cap$scale_scale,
		out_be0$cap$N,
		out_be0$cap$T
	)
	expect_equal(
		out_be0$res$lambda_star,
		out_be0$cap$fit$lambda[indep_be0$ind] * lambda_unit,
		tolerance = 1e-8
	)
	expect_identical(out_be0$res$lambda_star_model_size, indep_be0$model_size)
})
