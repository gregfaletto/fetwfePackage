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

#' @title Select Optimal Coefficients using BIC from Bridge or Lasso Fit
#' @description Selects the BIC-minimizing `lambda` from a `grpreg::gBridge()`
#'   (`0 < q < 1`) or adapted `glmnet::glmnet()` (`q = 1`) path fit (breaking
#'   ties by smallest non-zero feature count) and returns the coefficients
#'   back-transformed to the unscaled design.
#' @param fit A path-fit list with dense `(p + 1) x L` `beta` (intercept in row
#'   1) and length-`L` `lambda` (from `grpreg::gBridge()` or
#'   `.glmnet_to_path_fit()`).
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

#' @title Select Optimal Coefficients via Cross-Validation
#' @description Fits the penalized regression via `.cv_grpreg_label_free()`
#'   (`grpreg::cv.grpreg()` for `0 < q < 1`; `glmnet::cv.glmnet()` / 2-fold
#'   `glmnet::glmnet()` for `q = 1`) and returns the coefficients at
#'   `lambda.min` back-transformed to the unscaled design (matching
#'   `getBetaBIC()`'s return contract).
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
#' @description High-dimensional (`p >= NT`) debiasing (Theorem
#'   `debiased.highdim.thm` of Faletto 2025) requires a nuisance `theta_hat`
#'   with the convex `q = 1` lasso `l1` rate to control the Neyman-orthogonal
#'   remainder; the `q < 1` bridge is non-uniform (#303). Fits the exact `q = 1`
#'   lasso via `glmnet` (through `.cv_grpreg_label_free(..., gamma = 1)`, #617)
#'   on `X_final` after scaling `y_final` by `.bridge_response_scale()` for
#'   numeric conditioning against extreme response magnitudes (#428).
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

#' @title Pad a 1-column matrix for `glmnet`
#' @description `glmnet::glmnet()` requires at least 2 columns; appending a
#'   zero column leaves standardized active predictors and `lambda` unchanged
#'   and lets `.glmnet_to_path_fit()` strip the padded row.
#' @param X Numeric design matrix.
#' @return List with `X` (at least 2 columns) and `p_orig` (`ncol(X)`).
#' @keywords internal
#' @noRd
.glmnet_pad_x <- function(X) {
	p_orig <- ncol(X)
	X_use <- if (p_orig < 2L) cbind(X, 0) else X
	list(X = X_use, p_orig = p_orig)
}

#' @title Analytical null-model lasso `lambda_max`
#' @description Computes `max_j |x_j^T (y - mean(y))| / n` on the
#'   `1/n`-standardized non-zero-variance columns of `X`, matching
#'   `glmnet::glmnet(..., alpha = 1, standardize = TRUE)`'s largest penalty
#'   (paper `\eqref{opt.prob}` at `q = 1`; #617) without hitting
#'   `glmnet:::fix.lam()`'s `9.9e35` sentinel when `length(lambda) <= 2`.
#' @param X Numeric design matrix.
#' @param y Numeric response vector.
#' @return Non-negative numeric scalar (`0` when every column of `X` is
#'   constant).
#' @keywords internal
#' @noRd
.lasso_lambda_max <- function(X, y) {
	n <- nrow(X)
	Xc <- sweep(X, 2L, colMeans(X), "-")
	sds <- sqrt(colSums(Xc^2) / n)
	keep <- sds > 0
	if (!any(keep)) {
		return(0)
	}
	Xs <- sweep(Xc[, keep, drop = FALSE], 2L, sds[keep], "/")
	max(abs(crossprod(Xs, y - mean(y)))) / n
}

#' @title Detect a degenerate (constant-y or orthogonal-X) lasso problem
#' @description Returns `TRUE` when `y` is constant up to floating-point
#'   round-off or `X^T (y - mean(y))` is zero to machine precision relative to
#'   `sd(y)`. In either case `(a0 = mean(y), beta = 0)` is an exact global
#'   minimizer of the `q = 1` lasso objective for every `lambda >= 0`, whereas
#'   `glmnet` either errors (`y is constant`) or returns `lambda = c(NaN, 0, ...)`.
#' @param X Numeric design matrix.
#' @param y Numeric response vector.
#' @param lmax Optional precomputed `.lasso_lambda_max(X, y)`.
#' @return Logical scalar.
#' @keywords internal
#' @noRd
.is_lasso_null_problem <- function(X, y, lmax = .lasso_lambda_max(X, y)) {
	yc <- y - mean(y)
	y_sd <- sqrt(mean(yc^2))
	y_mag <- max(abs(y))
	y_sd <= 1e-13 * y_mag || lmax <= 1e-13 * y_sd
}

#' @title Construct a descending log-spaced `q = 1` lasso penalty grid
#' @description Builds the length-`nlambda` penalty sequence from `lmax` down
#'   to `lmax * ratio` (or ending at `0` when `ratio == 0`, with penultimate
#'   ratio matching `glmnet`'s `0.01` high-dim / `0.0001` low-dim default).
#' @param lmax Positive numeric scalar; largest penalty.
#' @param ratio Numeric scalar in `[0, 1)`; `lambda.min / lambda.max`.
#' @param nlambda Positive integer; grid length.
#' @param high_dim Logical scalar; `nrow(X) < ncol(X)`.
#' @return Numeric vector of length `nlambda`.
#' @keywords internal
#' @noRd
.lasso_lambda_grid <- function(lmax, ratio, nlambda, high_dim) {
	if (nlambda == 1L) {
		return(lmax)
	}
	if (ratio == 0) {
		penult_ratio <- if (high_dim) 0.01 else 0.0001
		return(c(
			exp(seq(
				log(lmax),
				log(lmax * penult_ratio),
				length.out = nlambda - 1L
			)),
			0
		))
	}
	exp(seq(log(lmax), log(lmax * ratio), length.out = nlambda))
}

#' @title Exact intercept-only null path fit for degenerate `q = 1` problems
#' @description Returns a dense `(p_orig + 1) x length(lam_grid)` path fit
#'   with intercept `mean(y)` and all slopes `0`, matching `.glmnet_to_path_fit()`.
#' @param p_orig Integer; number of predictors.
#' @param y Numeric response vector.
#' @param lam_grid Positive descending numeric penalty vector.
#' @return List with `beta` and `lambda`.
#' @keywords internal
#' @noRd
.glmnet_null_path_fit <- function(p_orig, y, lam_grid) {
	L <- length(lam_grid)
	beta_mat <- rbind(
		"(Intercept)" = rep(mean(y), L),
		matrix(0, nrow = p_orig, ncol = L)
	)
	list(beta = beta_mat, lambda = as.numeric(lam_grid))
}

#' @title Adapt a `glmnet` fit to the dense `(p + 1) x L` path-fit contract
#' @description Converts `gn_fit$a0` and sparse `gn_fit$beta` into the dense
#'   `(p_orig + 1) x L` `beta` + numeric `lambda` list consumed by
#'   `getBetaBIC()`, `getBetaCV()`, `.fit_q1_nuisance()`, and
#'   `.lambda_path_diagnostics()`. Strips any column padded by
#'   `.glmnet_pad_x()` and replaces `glmnet:::fix.lam()`'s `9.9e35` sentinel
#'   (or non-finite `lambda[1]`) when `lam_max_fallback` is supplied and
#'   `length(lambda) <= 2`.
#' @param gn_fit A fitted `glmnet` object.
#' @param p_orig Integer; original predictor count before any 1-column padding.
#' @param lam_max_fallback Optional numeric scalar to replace a `> 1e30` or
#'   non-finite `fix.lam` sentinel on auto-generated grids with `<= 2` lambdas.
#' @return List with `beta` (`(p_orig + 1) x L` numeric matrix) and `lambda`
#'   (numeric vector of length `L`).
#' @keywords internal
#' @noRd
.glmnet_to_path_fit <- function(gn_fit, p_orig, lam_max_fallback = NULL) {
	lam <- as.numeric(gn_fit$lambda)
	if (
		!is.null(lam_max_fallback) &&
			length(lam) >= 1L &&
			length(lam) <= 2L &&
			(!is.finite(lam[1L]) || lam[1L] > 1e30)
	) {
		lam[1L] <- as.numeric(lam_max_fallback)
	}
	a0 <- as.numeric(gn_fit$a0)
	beta_slopes <- as.matrix(gn_fit$beta)[seq_len(p_orig), , drop = FALSE]
	beta_mat <- rbind("(Intercept)" = a0, beta_slopes)
	list(beta = beta_mat, lambda = lam)
}

#' @title Fit an exact `q = 1` lasso path via `glmnet`
#' @description Solves the convex `q = 1` lasso path (paper `\eqref{opt.prob}`;
#'   #617) via `glmnet::glmnet(..., alpha = 1, standardize = TRUE)` on the
#'   `my_scale()`-standardized design. Uses direct calls (no `do.call()`).
#' @param X_final_scaled Numeric matrix; scaled design matrix.
#' @param y_final Numeric vector; scaled response vector.
#' @param lambda.max Numeric scalar or `NA`; optional largest penalty on the
#'   scaled problem.
#' @param lambda.min Numeric scalar in `[0, 1)` or `NA`; ratio of smallest to
#'   largest penalty (`lambda.min.ratio`).
#' @param nlambda Integer; number of penalties requested.
#' @return List with `fit` (from `.glmnet_to_path_fit()`).
#' @keywords internal
#' @noRd
.fit_lasso_glmnet_path <- function(
	X_final_scaled,
	y_final,
	lambda.max,
	lambda.min,
	nlambda
) {
	if (!is.na(lambda.min) && lambda.min >= 1) {
		stop(
			"For q = 1 (lasso), lambda.min is the ratio of the smallest to ",
			"largest penalty and must be in [0, 1); got ",
			format(lambda.min),
			".",
			call. = FALSE
		)
	}
	nlambda <- as.integer(nlambda)
	pad <- .glmnet_pad_x(X_final_scaled)
	lmax_auto <- .lasso_lambda_max(X_final_scaled, y_final)
	high_dim <- nrow(X_final_scaled) < ncol(X_final_scaled)

	if (.is_lasso_null_problem(X_final_scaled, y_final, lmax_auto)) {
		lmax <- if (!is.na(lambda.max)) as.numeric(lambda.max) else 1
		ratio <- if (!is.na(lambda.min)) {
			as.numeric(lambda.min)
		} else if (high_dim) {
			0.01
		} else {
			0.0001
		}
		lam_grid <- .lasso_lambda_grid(
			lmax = lmax,
			ratio = ratio,
			nlambda = nlambda,
			high_dim = high_dim
		)
		return(list(fit = .glmnet_null_path_fit(pad$p_orig, y_final, lam_grid)))
	}

	if (!is.na(lambda.max) || nlambda <= 2L || isTRUE(lambda.min == 0)) {
		# Nudge analytical lambda_max by 1e-12 so 1-ULP rounding does not leave
		# a dust nonzero slope at lambda[1] when lambda.max was not supplied.
		lmax <- if (!is.na(lambda.max)) {
			as.numeric(lambda.max)
		} else {
			lmax_auto * (1 + 1e-12)
		}
		ratio <- if (!is.na(lambda.min)) {
			as.numeric(lambda.min)
		} else if (high_dim) {
			0.01
		} else {
			0.0001
		}
		lam_grid <- .lasso_lambda_grid(
			lmax = lmax,
			ratio = ratio,
			nlambda = nlambda,
			high_dim = high_dim
		)
		gn_fit <- glmnet::glmnet(
			x = pad$X,
			y = y_final,
			alpha = 1,
			standardize = TRUE,
			lambda = lam_grid
		)
		return(list(
			fit = .glmnet_to_path_fit(
				gn_fit,
				p_orig = pad$p_orig,
				lam_max_fallback = NULL
			)
		))
	}

	gn_fit <- if (!is.na(lambda.min)) {
		glmnet::glmnet(
			x = pad$X,
			y = y_final,
			alpha = 1,
			standardize = TRUE,
			nlambda = nlambda,
			lambda.min.ratio = as.numeric(lambda.min)
		)
	} else {
		glmnet::glmnet(
			x = pad$X,
			y = y_final,
			alpha = 1,
			standardize = TRUE,
			nlambda = nlambda
		)
	}
	list(
		fit = .glmnet_to_path_fit(
			gn_fit,
			p_orig = pad$p_orig,
			lam_max_fallback = lmax_auto
		)
	)
}

#' @title Exact `q = 1` lasso CV with folds drawn over a label-free unit order
#' @description Runs `glmnet::cv.glmnet(..., alpha = 1, foldid = fold)` for
#'   `>= 3` non-degenerate folds, or an explicit K-fold `glmnet::glmnet()` loop
#'   when `length(unique(fold)) < 3L` (since `cv.glmnet()` requires
#'   `nfolds >= 3` while `fetwfe()`/`betwfe()` allow `cv_folds = 2L`) or when
#'   any training fold is constant / orthogonal to `X` (where the exact lasso
#'   fold prediction is the intercept-only mean `mean(y[tr])`). Uses direct
#'   calls (no `do.call()`) to preserve A12 static-analysis reachability from
#'   `.fit_band_for_family()`.
#' @param X Numeric matrix; `N * T` unit-major rows, then any ridge pseudo-rows.
#' @param y Numeric vector; one entry per row of `X`.
#' @param N,T Integer; number of units and periods.
#' @param cv_folds Integer; number of folds.
#' @param cv_seed Integer; seed for the fold draw.
#' @return List with `fit` (dense path-fit list), `lambda`, and `lambda.min`,
#'   matching `.cv_grpreg_at_min()`'s contract.
#' @keywords internal
#' @noRd
.cv_lasso_glmnet_label_free <- function(X, y, N, T, cv_folds, cv_seed) {
	pad <- .glmnet_pad_x(X)
	X_use <- pad$X
	p_orig <- pad$p_orig
	lmax_auto <- .lasso_lambda_max(X, y)

	if (.is_lasso_null_problem(X, y, lmax_auto)) {
		high_dim <- nrow(X) < ncol(X)
		lam_grid <- .lasso_lambda_grid(
			lmax = 1,
			ratio = if (high_dim) 0.01 else 0.0001,
			nlambda = 100L,
			high_dim = high_dim
		)
		null_fit <- .glmnet_null_path_fit(p_orig, y, lam_grid)
		return(list(
			fit = null_fit,
			lambda = lam_grid,
			lambda.min = lam_grid[1L]
		))
	}

	ord <- .cv_unit_order(X, N, T, y)

	.with_preserved_rng(cv_seed, {
		fold <- .cv_row_folds(
			n = length(y),
			N = N,
			T = T,
			K = cv_folds,
			ord = ord
		)
		uniq_folds <- sort(unique(fold))
		fold_is_null <- vapply(
			uniq_folds,
			function(k) {
				tr <- fold != k
				.is_lasso_null_problem(X[tr, , drop = FALSE], y[tr])
			},
			logical(1L)
		)
		if (length(uniq_folds) >= 3L && !any(fold_is_null)) {
			# cv.glmnet() enforces grouped = FALSE with a warning whenever
			# nobs / nfolds < 3 (e.g., tiny high-dim panels); pass it directly
			# to avoid spurious warnings on valid small panels.
			cv_gn <- glmnet::cv.glmnet(
				x = X_use,
				y = y,
				alpha = 1,
				foldid = fold,
				standardize = TRUE,
				grouped = length(y) >= 3L * length(uniq_folds)
			)
			fit <- .glmnet_to_path_fit(
				cv_gn$glmnet.fit,
				p_orig = p_orig,
				lam_max_fallback = lmax_auto
			)
			min_idx <- which.min(
				abs(as.numeric(cv_gn$lambda) - as.numeric(cv_gn$lambda.min))
			)
			return(list(
				fit = fit,
				lambda = fit$lambda,
				lambda.min = fit$lambda[min_idx]
			))
		}

		# Manual K-fold fallback (2-fold CV, or any fold whose training response
		# is constant / orthogonal to X): evaluate out-of-fold MSE over the
		# full-data penalty grid.
		full_gn <- glmnet::glmnet(
			x = X_use,
			y = y,
			alpha = 1,
			standardize = TRUE
		)
		full_fit <- .glmnet_to_path_fit(
			full_gn,
			p_orig = p_orig,
			lam_max_fallback = lmax_auto
		)
		lam <- full_fit$lambda
		fold_fits <- lapply(seq_along(uniq_folds), function(i) {
			if (fold_is_null[i]) {
				return(NULL)
			}
			tr <- fold != uniq_folds[i]
			glmnet::glmnet(
				x = X_use[tr, , drop = FALSE],
				y = y[tr],
				alpha = 1,
				lambda = lam,
				standardize = TRUE
			)
		})
		min_len <- min(
			length(lam),
			vapply(
				fold_fits,
				function(f) if (is.null(f)) length(lam) else length(f$lambda),
				integer(1L)
			)
		)
		lam <- lam[seq_len(min_len)]
		full_fit$lambda <- lam
		full_fit$beta <- full_fit$beta[, seq_len(min_len), drop = FALSE]

		sq_err <- matrix(NA_real_, nrow = length(y), ncol = min_len)
		for (i in seq_along(uniq_folds)) {
			te <- fold == uniq_folds[i]
			fk <- fold_fits[[i]]
			if (is.null(fk)) {
				# Constant / orthogonal training fold: exact lasso prediction is
				# mean(y[tr]) for every lambda.
				sq_err[te, ] <- (y[te] - mean(y[!te]))^2
				next
			}
			preds <- sweep(
				as.matrix(
					X_use[te, , drop = FALSE] %*%
						fk$beta[, seq_len(min_len), drop = FALSE]
				),
				2L,
				as.numeric(fk$a0)[seq_len(min_len)],
				"+"
			)
			sq_err[te, ] <- (y[te] - preds)^2
		}
		cvm <- colMeans(sq_err)
		lam_min <- lam[which.min(cvm)]
		list(fit = full_fit, lambda = lam, lambda.min = lam_min)
	})
}

#' @title Penalized CV with folds drawn over a label-free unit order
#' @description Shared CV wrapper for `getBetaCV()` and `.fit_q1_nuisance()`.
#'   Dispatches `gamma == 1` to `.cv_lasso_glmnet_label_free()` (`glmnet` exact
#'   lasso; paper `\eqref{opt.prob}`, #617) and `0 < gamma < 1` to
#'   `grpreg::cv.grpreg(penalty = "gBridge")`. Draws row folds over
#'   `.cv_unit_order()` via `.cv_row_folds()` and passes explicit fold IDs to
#'   the solver inside `.with_preserved_rng(cv_seed, ...)`, leaving the caller's
#'   `.Random.seed` untouched (#177, #524). Ordering is invariant to
#'   `my_scale()`'s increasing affine map up to floating-point ties (see
#'   `.cv_unit_order()` for the response keys).
#' @param X Numeric matrix; `N * T` unit-major rows, then any ridge pseudo-rows.
#' @param y Numeric vector; one entry per row of `X`.
#' @param N,T Integer; number of units and periods.
#' @param gamma Numeric; penalty exponent `q` in `(0, 1]`.
#' @param cv_folds Integer; number of folds.
#' @param cv_seed Integer; seed for the fold draw.
#' @return A CV fit list with `$fit`, `$lambda`, and `$lambda.min`.
#' @keywords internal
#' @noRd
.cv_grpreg_label_free <- function(X, y, N, T, gamma, cv_folds, cv_seed) {
	gamma <- as.double(gamma)
	if (gamma == 1) {
		return(.cv_lasso_glmnet_label_free(
			X = X,
			y = y,
			N = N,
			T = T,
			cv_folds = cv_folds,
			cv_seed = cv_seed
		))
	}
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

#' @title Column index of CV-selected lambda.min (exact match, guarded fallback)
#' @description Maps a CV fit's `lambda.min` to its column index in
#'   `cv_fit$fit$lambda` for both `getBetaCV()` and `.fit_q1_nuisance()`
#'   (#401). Both `cv.grpreg()` and `.cv_lasso_glmnet_label_free()` select
#'   `lambda.min` directly from `fit$lambda`, so `length(lam_idx) != 1L` occurs
#'   only on duplicate grid entries (takes the earliest column) or a broken
#'   upstream contract where `lambda.min` is absent from `fit$lambda` (rejected
#'   by `all.equal()`, rather than silently taking the nearest neighbor; #431).
#' @param cv_fit A CV fit list (with `$lambda.min` and `$fit$lambda`).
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

#' Dispatch `glmnet::glmnet()` (`q == 1`, exact lasso) or `grpreg::gBridge()`
#' (`0 < q < 1`) with optional `lambda.max` / `lambda.min`.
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

	if (q == 1) {
		out <- .fit_lasso_glmnet_path(
			X_final_scaled = X_final_scaled,
			y_final = y_final,
			lambda.max = lambda.max,
			lambda.min = lambda.min,
			nlambda = nlambda
		)
		if (verbose) {
			message("Done! Time for estimation:")
			message(Sys.time() - t0)
		}
		return(out)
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

#' Extract `lambda.max`, `lambda.min`, and endpoint model sizes from a bridge or
#' lasso path fit regardless of whether `fit$lambda` is increasing (`gBridge`)
#' or decreasing (`glmnet`).
#' @keywords internal
#' @noRd
.lambda_path_diagnostics <- function(fit) {
	max_idx <- which.max(fit$lambda)
	min_idx <- which.min(fit$lambda)
	list(
		lambda.max = fit$lambda[max_idx],
		lambda.min = fit$lambda[min_idx],
		# Exclude unpenalized intercept in row 1 so sizes count selected features.
		lambda.max_model_size = sum(fit$beta[-1, max_idx] != 0),
		lambda.min_model_size = sum(fit$beta[-1, min_idx] != 0)
	)
}

#' Positive, finite response scale for bridge (`grpreg`) and lasso (`glmnet`)
#' fits: `sqrt(sig_eps_sq)` if finite positive scalar; else `stats::sd(y)` if
#' finite positive; else `1` (used both for response scaling and
#' `.simultaneous_cis_impl()`'s degeneracy reference).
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
#' rescales `lambda.max` (`lambda.min` is passed through as a ratio to
#' `.fit_bridge_with_lambda_path()`), and converts `theta_hat`, `fit$lambda`,
#' and lambda diagnostics back to original units.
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
		# CV builds its own lambda grid; warn if BIC grid knobs were passed.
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
