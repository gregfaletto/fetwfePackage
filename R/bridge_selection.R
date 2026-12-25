# Bridge-regression coefficient selection and response-scaling helpers.

# Convergence tolerance and cumulative path iteration cap for `grpreg` bridge
# solves (paper Eq. `opt.prob`; #525).
.BRIDGE_EPS <- 1e-5
.BRIDGE_MAX_ITER <- 1000000L

#' @title Back-transform scaled bridge coefficients to the unscaled design
#' @description Maps a length-`(p + 1)` coefficient vector (intercept first)
#'   from the `my_scale()`-centered/scaled design back to the unscaled design.
#' @keywords internal
#' @noRd
.untransform_scaled_theta <- function(
	theta_hat_scaled,
	p,
	scale_center,
	scale_scale
) {
	if (length(theta_hat_scaled) != p + 1L) {
		stop(
			"theta_hat_scaled length (",
			length(theta_hat_scaled),
			") does not match p + 1 (",
			p + 1L,
			")."
		)
	}
	if (length(scale_scale) != p) {
		stop("Length of scale_scale does not match number of predictors (p).")
	}
	if (length(scale_center) != p) {
		stop("Length of scale_center does not match number of predictors (p).")
	}
	adjusted <- theta_hat_scaled
	slopes_scaled <- theta_hat_scaled[2:(p + 1L)]
	adjusted[2:(p + 1L)] <- slopes_scaled / scale_scale
	adjusted[1L] <- theta_hat_scaled[1L] -
		sum(scale_center * (slopes_scaled / scale_scale))
	adjusted
}

#' @title Select Optimal Coefficients using BIC from gBridge Fit
#' @description Selects the BIC-minimizing `lambda` from a `grpreg::gBridge()`
#'   fit (breaking ties by smallest non-zero feature count) and returns the
#'   coefficients back-transformed to the unscaled design.
#' @param fit A `gBridge` fit object from `grpreg::gBridge()`.
#' @param N,T Integer; number of unique units and time periods.
#' @param p Integer; number of predictors in `X_mod` (excluding intercept).
#' @param X_mod Numeric matrix; un-whitened, unscaled design matrix used to
#'   evaluate SSE against `y`.
#' @param y Numeric vector of length `N * T`; un-whitened response, in the
#'   units `.dispatch_bridge_selection()` fits it in.
#' @param scale_center,scale_scale Numeric vectors of length `p`; centering and
#'   scaling from `my_scale()` on the GLS-transformed design `X_final`.
#' @return A list with `theta_hat` (length `p + 1`, intercept first, unscaled),
#'   `lambda_star_ind`, and `lambda_star_model_size` (excluding intercept).
#' @keywords internal
#' @noRd
getBetaBIC <- function(fit, N, T, p, X_mod, y, scale_center, scale_scale) {
	stopifnot(length(y) == N * T)
	stopifnot(nrow(fit$beta) == p + 1)

	beta_s <- fit$beta[2:(p + 1), , drop = FALSE]

	beta_hat <- beta_s / scale_scale
	# Under compound-symmetric GLS whitening (paper eq. g.def / opt.prob),
	# sigma * Omega^{-1/2} 1 = c * 1 scales the fitted intercept by c; evaluate
	# the un-whitened intercept directly on (y, X_mod) for BIC scoring (#590).
	eta_hat <- mean(y) - as.vector(crossprod(colMeans(X_mod), beta_hat))

	mse_hat <- sse_bridge(
		eta_hat,
		beta_hat,
		y = y,
		X_mod = X_mod,
		N = N,
		T = T
	)

	# Selected feature count excluding the always-present unpenalized intercept
	# in row 1 (a constant BIC offset that does not affect argmin or tie-break).
	model_sizes <- as.integer(colSums(fit$beta[-1, , drop = FALSE] != 0))

	# Double arithmetic avoids integer overflow in N * T (which would make BICs
	# NA and empty `which(BICs == min(BICs))`).
	nt_double <- as.numeric(N) * as.numeric(T)
	# Floor mse_hat relative to var(y) so an interpolating lambda (mse_hat == 0)
	# does not give log(0) = -Inf and win BIC regardless of model size (#403).
	# Relative scaling (R^2 >= 1 - eps) is invariant to the units of y;
	# .Machine$double.xmin keeps log() finite for a constant response.
	var_y <- mean((y - mean(y))^2)
	mse_floor <- max(.Machine$double.eps * var_y, .Machine$double.xmin)
	# If var_y overflows to Inf, an infinite floor would tie every lambda; fall
	# back to the smallest positive double so log() stays finite.
	if (!is.finite(mse_floor)) {
		mse_floor <- .Machine$double.xmin
	}
	if (any(mse_hat <= mse_floor)) {
		warning(
			"getBetaBIC(): at least one lambda interpolates the response ",
			"(residual MSE is zero to double precision relative to var(y)), ",
			"which would make its BIC -Inf; flooring MSE at ",
			".Machine$double.eps * var(y). This most often arises in the ",
			"p >= NT / gls = FALSE corner; the BIC-selected lambda may over-fit.",
			call. = FALSE
		)
	}
	BICs <- nt_double *
		log(pmax(mse_hat, mse_floor)) +
		model_sizes * log(nt_double)

	lambda_star_ind <- which(BICs == min(BICs))
	if (length(lambda_star_ind) == 1) {
		lambda_star_final_ind <- lambda_star_ind
		theta_hat <- fit$beta[, lambda_star_final_ind]
	} else {
		# Choose smallest model size among models with equal BIC
		model_sizes_star <- model_sizes[lambda_star_ind]
		min_model_size_ind <- which(model_sizes_star == min(model_sizes_star))
		lambda_star_final_ind <- lambda_star_ind[min_model_size_ind][1]
		stopifnot(length(lambda_star_final_ind) == 1)
		theta_hat <- fit$beta[, lambda_star_final_ind]
	}
	stopifnot(length(lambda_star_final_ind) == 1)
	stopifnot(length(theta_hat) == p + 1)
	stopifnot(all(!is.na(theta_hat)))

	adjusted_theta_hat <- .untransform_scaled_theta(
		theta_hat_scaled = theta_hat,
		p = p,
		scale_center = scale_center,
		scale_scale = scale_scale
	)

	return(list(
		theta_hat = adjusted_theta_hat,
		lambda_star_ind = lambda_star_final_ind,
		lambda_star_model_size = model_sizes[lambda_star_final_ind]
	))
}

#' @title Select Optimal Coefficients via 10-fold CV on `cv.grpreg`
#' @description Fits the bridge-penalized regression with `grpreg::cv.grpreg()`
#'   via `.cv_grpreg_label_free()` and returns the coefficients at `lambda.min`
#'   back-transformed to the unscaled design (matching `getBetaBIC()`'s return
#'   contract).
#' @param X_final_scaled Numeric matrix; scaled GLS-transformed design.
#' @param N,T Integer; number of unique units and time periods.
#' @param p Integer; number of predictors in `X_final_scaled` (excluding intercept).
#' @param scale_center,scale_scale Numeric vectors of length `p`; centering and
#'   scaling from `my_scale()`.
#' @param y_final Numeric vector; `.dispatch_bridge_selection()`'s `y_final`,
#'   in the units that function fits it in.
#' @param gamma Numeric scalar; bridge-penalty exponent `q`.
#' @param cv_folds Integer; number of CV folds.
#' @param cv_seed Integer or NULL; if NULL, defaults to `as.integer(N * T)`.
#' @return A list with `theta_hat`, `lambda_star_ind`, and
#'   `lambda_star_model_size` (matching `getBetaBIC()`'s shape).
#' @keywords internal
#' @noRd
getBetaCV <- function(
	X_final_scaled,
	y_final,
	N,
	T,
	p,
	scale_center,
	scale_scale,
	gamma,
	cv_folds,
	cv_seed
) {
	if (is.null(cv_seed)) {
		# Guard N * T > .Machine$integer.max so as.integer() does not silently
		# produce NA_integer_ for set.seed().
		nt_double <- as.numeric(N) * as.numeric(T)
		if (nt_double > .Machine$integer.max) {
			warning(
				"Default cv_seed (N * T = ",
				format(nt_double, scientific = FALSE),
				") exceeds .Machine$integer.max; clipping. ",
				"Pass cv_seed = <integer> to silence."
			)
			cv_seed <- .Machine$integer.max
		} else {
			cv_seed <- as.integer(nt_double)
		}
	}
	# When add_ridge = TRUE, X_final_scaled includes the p appended ridge
	# pseudo-rows (response 0), so they enter CV folds and error. Accepted as-is:
	# at the default lambda_ridge the contamination is numerically negligible,
	# and excluding them would change the selected lambda (#403).
	cv_fit <- .cv_grpreg_label_free(
		X = X_final_scaled,
		y = y_final,
		N = N,
		T = T,
		gamma = gamma,
		cv_folds = cv_folds,
		cv_seed = cv_seed
	)

	lam_idx <- .cv_grpreg_at_min(cv_fit)
	stopifnot(nrow(cv_fit$fit$beta) == p + 1L)

	theta_hat_full <- cv_fit$fit$beta[, lam_idx]
	stopifnot(length(theta_hat_full) == p + 1L)
	stopifnot(all(!is.na(theta_hat_full)))

	adjusted_theta_hat <- .untransform_scaled_theta(
		theta_hat_scaled = theta_hat_full,
		p = p,
		scale_center = scale_center,
		scale_scale = scale_scale
	)

	list(
		theta_hat = adjusted_theta_hat,
		lambda_star_ind = lam_idx,
		lambda_star_model_size = sum(theta_hat_full[-1] != 0),
		fit = cv_fit$fit,
		cv_seed = cv_seed
	)
}

#' @title Fit the high-dimensional debiased nuisance as a `q = 1` fused lasso
#' @description High-dimensional (`p >= NT`) debiasing requires a nuisance
#'   `theta_hat` with the convex `q = 1` lasso `l1` rate to control the
#'   Neyman-orthogonal remainder; the `q < 1` bridge is non-uniform (#303).
#'   Fits `grpreg::cv.grpreg(penalty = "gBridge", gamma = 1)` (lasso on
#'   singleton groups) on `X_final` after scaling `y_final` by
#'   `.bridge_response_scale()` so `grpreg`'s absolute `delta` cannot zero the
#'   nuisance of a small-valued response (#428); at `q = 1` the standardized
#'   grid maps back to the unstandardized one wherever `delta` does not bind.
#'
#'   **Determinism contract:** `debiasedATT()` and
#'   `.simultaneous_bootstrap_regression_highdim()` must get the identical
#'   nuisance so the high-dim band center matches `debiasedATT()$att`. The seed
#'   is derived from `N * T` (not `fit$cv_seed`, which is `NA` for BIC fits),
#'   and `.with_preserved_rng()` leaves the caller's RNG untouched.
#' @param X_final Numeric matrix; `NT x p` unscaled, fusion + GLS-transformed
#'   design (`fit$internal$X_final`).
#' @param y_final Numeric vector of length `NT`; GLS-transformed response
#'   (truncated to `NT` rows when `add_ridge = TRUE`).
#' @param N,T Integer; number of units and time periods.
#' @param cv_folds Integer; number of CV folds (fixed by callers for determinism).
#' @return Numeric vector of length `p + 1` (intercept first) on the original
#'   response scale.
#' @keywords internal
#' @noRd
.fit_q1_nuisance <- function(X_final, y_final, N, T, cv_folds = 10L) {
	p <- ncol(X_final)
	X_scaled <- my_scale(X_final)
	scale_center <- attr(X_scaled, "scaled:center")
	scale_scale <- attr(X_scaled, "scaled:scale")
	cv_seed <- .clip_seed_to_int_max(as.numeric(N) * as.numeric(T))
	resp_scale <- .bridge_response_scale(y = y_final)
	cv_fit <- .cv_grpreg_label_free(
		X = X_scaled,
		y = y_final / resp_scale,
		N = N,
		T = T,
		gamma = 1,
		cv_folds = cv_folds,
		cv_seed = cv_seed
	)
	lam_idx <- .cv_grpreg_at_min(cv_fit)
	stopifnot(nrow(cv_fit$fit$beta) == p + 1L)
	theta_scaled <- cv_fit$fit$beta[, lam_idx]
	stopifnot(length(theta_scaled) == p + 1L, all(!is.na(theta_scaled)))
	theta <- .untransform_scaled_theta(
		theta_hat_scaled = theta_scaled,
		p = p,
		scale_center = scale_center,
		scale_scale = scale_scale
	)
	theta * resp_scale
}

#' @title `grpreg::cv.grpreg()` with folds drawn over a label-free unit order
#' @description Shared CV wrapper for `getBetaCV()` and `.fit_q1_nuisance()`.
#'   Draws row folds over `.cv_unit_order()` via `.cv_row_folds()` and passes
#'   `fold =` to `cv.grpreg()`, which skips `cv.grpreg()`'s internal RNG. Uses
#'   `.with_preserved_rng(cv_seed, ...)` rather than `cv.grpreg(seed = )`
#'   because `cv.grpreg()`'s `seed` semantics varied across versions and do not
#'   apply when `fold =` is supplied, while `.with_preserved_rng()` leaves the
#'   caller's `.Random.seed` untouched (#177, #524). Ordering is invariant to
#'   `my_scale()`'s increasing affine map up to floating-point ties (see
#'   `.cv_unit_order()` for the response keys).
#' @param X Numeric matrix; `N * T` unit-major rows, then any ridge pseudo-rows.
#' @param y Numeric vector; one entry per row of `X`.
#' @param N,T Integer; number of units and periods.
#' @param gamma Numeric; bridge exponent for `cv.grpreg(penalty = "gBridge")`.
#' @param cv_folds Integer; number of folds.
#' @param cv_seed Integer; seed for the fold draw.
#' @return The `cv.grpreg()` fit.
#' @keywords internal
#' @noRd
.cv_grpreg_label_free <- function(X, y, N, T, gamma, cv_folds, cv_seed) {
	gamma <- as.double(gamma)
	ord <- .cv_unit_order(X, N, T, y)
	.with_preserved_rng(cv_seed, {
		fold <- .cv_row_folds(
			n = length(y),
			N = N,
			T = T,
			K = cv_folds,
			ord = ord
		)
		cv_fit <- grpreg::cv.grpreg(
			X = X,
			y = y,
			penalty = "gBridge",
			gamma = gamma,
			fold = fold,
			eps = .BRIDGE_EPS,
			max.iter = .BRIDGE_MAX_ITER
		)
		if (length(cv_fit$lambda) < 100L) {
			warning(
				"grpreg::cv.grpreg() truncated the penalty path to ",
				length(cv_fit$lambda),
				" of 100 penalties after reaching the iteration limit (",
				.BRIDGE_MAX_ITER,
				"); larger penalties were dropped and cross-validation ",
				"may select an overly dense model.",
				call. = FALSE
			)
		}
		cv_fit
	})
}

#' @title Column index of cv.grpreg's lambda.min (exact match, guarded fallback)
#' @description Maps `cv.grpreg()`'s `lambda.min` to its column index in
#'   `cv_fit$fit$lambda` for both `getBetaCV()` and `.fit_q1_nuisance()`
#'   (#401). `cv.grpreg()` selects `lambda.min` directly from `fit$lambda`, so
#'   `length(lam_idx) != 1L` occurs only on duplicate grid entries (takes the
#'   earliest column) or a broken upstream contract where `lambda.min` is absent
#'   from `fit$lambda` (rejected by `all.equal()`, rather than silently taking
#'   the nearest neighbor; #431).
#' @param cv_fit A `cv.grpreg` fit (with `$lambda.min` and `$fit$lambda`).
#' @return Integer column index (guaranteed length 1).
#' @keywords internal
#' @noRd
.cv_grpreg_at_min <- function(cv_fit) {
	lambda_star <- cv_fit$lambda.min
	lam_idx <- which(cv_fit$fit$lambda == lambda_star)
	if (length(lam_idx) != 1L) {
		lam_idx <- which.min(abs(cv_fit$fit$lambda - lambda_star))
		stopifnot(isTRUE(all.equal(cv_fit$fit$lambda[lam_idx], lambda_star)))
	}
	# Guards zero-length lambda.min against a non-empty grid, where
	# all.equal(numeric(0), numeric(0)) returns TRUE.
	stopifnot(length(lam_idx) == 1L)
	lam_idx
}

#' Compute MSE (`SSE / (N * T)`) for each column of `beta_hat` (vector accepted
#' as one column) with corresponding intercepts `eta_hat`.
#' @keywords internal
#' @noRd
sse_bridge <- function(eta_hat, beta_hat, y, X_mod, N, T) {
	beta_hat <- as.matrix(beta_hat)
	stopifnot(nrow(beta_hat) == ncol(X_mod))
	stopifnot(length(eta_hat) == ncol(beta_hat))

	y_hat <- sweep(X_mod %*% beta_hat, 2, eta_hat, "+")
	stopifnot(nrow(y_hat) == N * T)

	ret <- colSums((y - y_hat)^2) / (N * T)

	stopifnot(!anyNA(ret))
	stopifnot(all(ret >= 0))

	return(ret)
}

#' Dispatch `grpreg::gBridge()` with optional `lambda.max` / `lambda.min`.
#' @keywords internal
#' @noRd
.fit_bridge_with_lambda_path <- function(
	X_final_scaled,
	y_final,
	q,
	lambda.max,
	lambda.min,
	nlambda,
	verbose
) {
	q <- as.double(q)
	if (verbose) {
		message("Estimating bridge regression...")
		t0 <- Sys.time()
	}

	gargs <- list(
		X = X_final_scaled,
		y = y_final,
		gamma = q,
		nlambda = nlambda,
		eps = .BRIDGE_EPS,
		max.iter = .BRIDGE_MAX_ITER
	)
	if (!is.na(lambda.max)) {
		gargs$lambda.max <- lambda.max
	}
	if (!is.na(lambda.min)) {
		gargs$lambda.min <- lambda.min
	}
	fit <- do.call(grpreg::gBridge, gargs, quote = TRUE)
	if (length(fit$lambda) < nlambda) {
		warning(
			"grpreg::gBridge() truncated the penalty path to ",
			length(fit$lambda),
			" of ",
			nlambda,
			" penalties after reaching the iteration limit (",
			.BRIDGE_MAX_ITER,
			"); larger penalties were dropped and BIC may select an ",
			"overly dense model.",
			call. = FALSE
		)
	}

	if (verbose) {
		message("Done! Time for estimation:")
		message(Sys.time() - t0)
	}

	list(fit = fit)
}

#' Extract `lambda.max`, `lambda.min`, and endpoint model sizes from a `gBridge`
#' fit (column 1 = smallest lambda / largest model; last column = largest
#' lambda / smallest model).
#' @keywords internal
#' @noRd
.lambda_path_diagnostics <- function(fit) {
	list(
		lambda.max = max(fit$lambda),
		lambda.min = min(fit$lambda),
		# Exclude unpenalized intercept in row 1 so sizes count selected features.
		lambda.max_model_size = sum(fit$beta[-1, ncol(fit$beta)] != 0),
		lambda.min_model_size = sum(fit$beta[-1, 1] != 0)
	)
}

#' Positive, finite response scale for `grpreg` bridge fits: `sqrt(sig_eps_sq)`
#' if finite positive scalar; else `stats::sd(y)` if finite positive; else `1`
#' (used both for bridge standardization and `.simultaneous_cis_impl()`'s
#' degeneracy reference).
#' @keywords internal
#' @noRd
.bridge_response_scale <- function(sig_eps_sq = NA_real_, y = NULL) {
	if (
		is.numeric(sig_eps_sq) &&
			length(sig_eps_sq) == 1L &&
			is.finite(sig_eps_sq) &&
			sig_eps_sq > 0
	) {
		return(sqrt(as.numeric(sig_eps_sq)))
	}
	if (!is.null(y)) {
		s <- stats::sd(as.numeric(y))
		if (is.finite(s) && s > 0) {
			return(s)
		}
	}
	1
}

#' Shared BIC/CV bridge-selection dispatch for `fetwfe_core()` and
#' `betwfe_core()`. Divides `y_final` (GLS-transformed when `gls = TRUE`, plus
#' any ridge pseudo-rows) and `y_bic` by `s = .bridge_response_scale(sig_eps_sq)`
#' (`s = 1` when `gls = FALSE`, so `gls = FALSE` is unstandardized; #490),
#' rescales `lambda.max` (`lambda.min` is a fraction in `grpreg`), and converts
#' `theta_hat`, `fit$lambda`, and lambda diagnostics back to original units.
#' @keywords internal
#' @noRd
.dispatch_bridge_selection <- function(
	lambda_selection,
	X_final_scaled,
	y_final,
	q,
	lambda.max,
	lambda.min,
	nlambda,
	cv_folds,
	cv_seed,
	N,
	T,
	p,
	X_mod_bic,
	y_bic,
	scale_center,
	scale_scale,
	verbose,
	sig_eps_sq
) {
	# On y / resp_scale, a penalty lambda is lambda / resp_scale^(2 - q)
	# (paper \eqref{opt.prob}; #490 for gls = FALSE fits).
	resp_scale <- .bridge_response_scale(sig_eps_sq)
	lambda_unit <- resp_scale^(2 - q)
	y_final <- y_final / resp_scale
	y_bic <- y_bic / resp_scale
	if (!is.na(lambda.max)) {
		lambda.max <- lambda.max / lambda_unit
	}

	if (lambda_selection == "bic") {
		bridge_fit <- .fit_bridge_with_lambda_path(
			X_final_scaled = X_final_scaled,
			y_final = y_final,
			q = q,
			lambda.max = lambda.max,
			lambda.min = lambda.min,
			nlambda = nlambda,
			verbose = verbose
		)
		res <- getBetaBIC(
			fit = bridge_fit$fit,
			N = N,
			T = T,
			p = p,
			X_mod = X_mod_bic,
			y = y_bic,
			scale_center = scale_center,
			scale_scale = scale_scale
		)
		fit <- bridge_fit$fit
		cv_seed_used <- NA_integer_
	} else {
		# cv.grpreg builds its own lambda grid; warn if BIC grid knobs were passed.
		if (!is.na(lambda.max) || !is.na(lambda.min) || nlambda != 100) {
			warning(
				"lambda.max, lambda.min, and nlambda are ignored under ",
				"lambda_selection = 'cv' (cross-validation builds its own lambda ",
				"grid). Set lambda_selection = 'bic' to use a custom lambda grid, ",
				"or omit these arguments to silence this warning.",
				call. = FALSE
			)
		}
		if (verbose) {
			message("Estimating bridge regression with 10-fold CV...")
			t0 <- Sys.time()
		}
		res <- getBetaCV(
			X_final_scaled = X_final_scaled,
			y_final = y_final,
			N = N,
			T = T,
			p = p,
			scale_center = scale_center,
			scale_scale = scale_scale,
			gamma = q,
			cv_folds = cv_folds,
			cv_seed = cv_seed
		)
		if (verbose) {
			message("Done! Time for estimation:")
			message(Sys.time() - t0)
		}
		fit <- res$fit
		cv_seed_used <- as.integer(res$cv_seed)
	}

	fit$lambda <- fit$lambda * lambda_unit
	diag <- .lambda_path_diagnostics(fit)
	list(
		theta_hat = res$theta_hat * resp_scale,
		lambda_star_ind = res$lambda_star_ind,
		lambda_star_model_size = res$lambda_star_model_size,
		fit = fit,
		lambda.max = diag$lambda.max,
		lambda.min = diag$lambda.min,
		lambda.max_model_size = diag$lambda.max_model_size,
		lambda.min_model_size = diag$lambda.min_model_size,
		cv_seed_used = cv_seed_used
	)
}
