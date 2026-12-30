# Bridge-regression coefficient selection and response-scaling helpers.

# Convergence tolerance and cumulative path iteration cap for `grpreg` bridge
# solves (paper Eq. `opt.prob`; #525).
.BRIDGE_EPS <- 1e-5
.BRIDGE_MAX_ITER <- 1000000L

# Noise-anchored default penalty-grid controls for `n > p` fits (#701).
.LAMBDA_GRID_NOISE_MULT <- 0.005
.LAMBDA_MIN_RATIO_FLOOR <- 1e-8
.LAMBDA_AUTO_NLAMBDA_MAX <- 200L
.BRIDGE_WARM_START_MULTS <- c(1e-4, 1e-2)
.BRIDGE_TRIAL_MAX_ITER_FLOOR <- 2000L
.BRIDGE_TRIAL_MAX_ITER_CAP <- 50000L
.BRIDGE_TRIAL_WORK_BUDGET <- 1e10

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
#' @description Fits the penalized regression via `.cv_grpreg_label_free()` and
#'   returns the coefficients at `lambda.min` back-transformed to the unscaled
#'   design (matching `getBetaBIC()`'s return contract).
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
#' @param lambda.max Numeric scalar or `NA`; optional largest penalty on the
#'   scaled problem.
#' @param lambda.min Numeric scalar in `[0, 1)` or `NA`; ratio of smallest to
#'   largest penalty (`lambda.min / lambda.max`).
#' @param nlambda Positive integer; number of penalties in the grid.
#' @param warm_start Logical; when `TRUE` on `0 < gamma < 1`, prepends two
#'   smaller warm-start penalties before fitting and drops them prior to CV
#'   selection (#701).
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
	cv_seed,
	lambda.max = NA,
	lambda.min = NA,
	nlambda = 100L,
	warm_start = FALSE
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
	# When add_ridge = TRUE, X_final_scaled includes p appended ridge pseudo-rows;
	# `.cv_grpreg_label_free()` draws folds and evaluates out-of-fold MSE strictly
	# on the N * T real rows while keeping all p ridge rows in every training fold
	# (#618).
	cv_fit <- .cv_grpreg_label_free(
		X = X_final_scaled,
		y = y_final,
		N = N,
		T = T,
		gamma = gamma,
		cv_folds = cv_folds,
		cv_seed = cv_seed,
		lambda.max = lambda.max,
		lambda.min = lambda.min,
		nlambda = nlambda,
		warm_start = warm_start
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
	# Cap the nuisance grid at 0.05 * lambda_max (matching grpreg's p >= n
	# default, including at p == NT) so row-split CV on gls = FALSE panels does
	# not overfit unit effects and shrink residuals for simultaneousCIs().
	cv_fit <- .cv_grpreg_label_free(
		X = X_scaled,
		y = y_final / resp_scale,
		N = N,
		T = T,
		gamma = 1,
		cv_folds = cv_folds,
		cv_seed = cv_seed,
		lambda_min_ratio = 0.05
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
#'   `1/n`-standardized non-constant columns of `X` (`sds > 0` and
#'   `!.const_cols(X)`), matching
#'   `glmnet::glmnet(..., alpha = 1, standardize = TRUE)`'s largest penalty on
#'   non-constant columns (paper `\eqref{opt.prob}` at `q = 1`; #617) without
#'   hitting `glmnet:::fix.lam()`'s `9.9e35` sentinel when
#'   `length(lambda) <= 2`.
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
	keep <- (sds > 0) & !.const_cols(X)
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
#' @param high_dim Logical scalar; `nrow(X) <= ncol(X)`.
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
#'   `.glmnet_pad_x()`.
#' @param gn_fit A fitted `glmnet` object.
#' @param p_orig Integer; original predictor count before any 1-column padding.
#' @return List with `beta` (`(p_orig + 1) x L` numeric matrix) and `lambda`
#'   (numeric vector of length `L`).
#' @keywords internal
#' @noRd
.glmnet_to_path_fit <- function(gn_fit, p_orig) {
	lam <- as.numeric(gn_fit$lambda)
	a0 <- as.numeric(gn_fit$a0)
	beta_slopes <- as.matrix(gn_fit$beta)[seq_len(p_orig), , drop = FALSE]
	beta_mat <- rbind("(Intercept)" = a0, beta_slopes)
	list(beta = beta_mat, lambda = lam)
}

#' @title Prepare `q = 1` lasso penalty grid and null-problem flag
#' @description Single-sources `q = 1` lasso penalty-grid setup across
#'   `.fit_lasso_glmnet_path()`, `.cv_lasso_glmnet_label_free()`, and
#'   `.cv_augmented_label_free()` using direct calls only (preserving A12
#'   static-analysis reachability).
#' @param X Numeric design matrix (real rows).
#' @param y Numeric response vector (real rows).
#' @param lambda.max Numeric scalar or `NA`; optional largest penalty.
#' @param lambda.min Numeric scalar in `[0, 1)` or `NA`; ratio of smallest to
#'   largest penalty.
#' @param lambda_min_ratio Optional numeric scalar in `[0, 1)`; when non-`NULL`,
#'   takes precedence over `lambda.min`.
#' @param nlambda Positive integer; grid length.
#' @return List with `lam_grid` (numeric vector) and `is_null` (logical scalar).
#' @keywords internal
#' @noRd
.prepare_lasso_lambda_grid <- function(
	X,
	y,
	lambda.max = NA,
	lambda.min = NA,
	lambda_min_ratio = NULL,
	nlambda = 100L
) {
	nlambda <- as.integer(nlambda)
	lmax_auto <- .lasso_lambda_max(X, y)
	high_dim <- nrow(X) <= ncol(X)
	is_null <- .is_lasso_null_problem(X, y, lmax_auto)
	lmax <- if (!is.na(lambda.max)) {
		as.numeric(lambda.max)
	} else if (is_null) {
		1
	} else {
		# Nudge analytical lambda_max by 1e-12 so 1-ULP rounding does not leave
		# a dust nonzero slope at lambda[1].
		lmax_auto * (1 + 1e-12)
	}
	ratio <- if (!is.null(lambda_min_ratio)) {
		as.numeric(lambda_min_ratio)
	} else if (!is.na(lambda.min)) {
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
	list(lam_grid = lam_grid, is_null = is_null)
}

#' @title Analytical null-model bridge `lambda_max`
#' @description Matches `grpreg:::setupLambda.gBridge()`'s automatic `lambda.max`
#'   on real rows `(X, y)`, filtering columns with `sds <= 1e-6` or
#'   `.const_cols(X)`.
#' @param X Numeric matrix; real-row design matrix.
#' @param y Numeric vector; real-row response vector.
#' @param gamma Numeric scalar in `(0, 1)`; bridge exponent `q`.
#' @return Non-negative numeric scalar (`0` when every column of `X` is
#'   constant or below the `1e-6` SD floor).
#' @keywords internal
#' @noRd
.bridge_lambda_max <- function(X, y, gamma) {
	n <- nrow(X)
	gamma <- as.double(gamma)
	Xc <- sweep(X, 2L, colMeans(X), "-")
	sds <- sqrt(colSums(Xc^2) / n)
	# Match grpreg:::newXG()'s `scale > 1e-06` floor while filtering
	# constant-column centering dust via `.const_cols()`.
	keep <- (sds > 1e-6) & !.const_cols(X)
	lmax_lasso <- if (!any(keep)) {
		0
	} else {
		Xs <- sweep(Xc[, keep, drop = FALSE], 2L, sds[keep], "/")
		max(abs(crossprod(Xs, y - mean(y)))) / n
	}
	lmax_lasso * (0.35^(1 - gamma)) / gamma
}

#' @title Compute iteration budget for a `gBridge` convergence trial
#' @description Scales the short convergence-trial iteration cap inversely with
#'   `n * p` (capped above at `.BRIDGE_TRIAL_MAX_ITER_CAP` and floored at
#'   `.BRIDGE_TRIAL_MAX_ITER_FLOOR`, i.e., `2000L`) so small panels get enough
#'   iterations for collinear covariates and large panels still have enough
#'   budget to converge (#701). Uses direct calls only (A12-safe).
#' @param n Positive integer row count of `X_real`.
#' @param p Positive integer column count of `X_real`.
#' @return Positive integer iteration limit.
#' @keywords internal
#' @noRd
.bridge_trial_max_iter <- function(n, p) {
	work <- as.double(n) * as.double(p)
	if (!is.finite(work) || work <= 0) {
		return(.BRIDGE_TRIAL_MAX_ITER_CAP)
	}
	as.integer(max(
		.BRIDGE_TRIAL_MAX_ITER_FLOOR,
		min(
			.BRIDGE_TRIAL_MAX_ITER_CAP,
			floor(.BRIDGE_TRIAL_WORK_BUDGET / work)
		)
	))
}

#' @title Check whether a `gBridge` path converged cleanly across all penalties
#' @description Returns `TRUE` when `fit` is non-`NULL`, retains all
#'   `n_expected` penalties in `fit$lambda`, and (whenever `fit$iter` is
#'   present) kept total iterations `sum(fit$iter)` strictly below `max_iter`
#'   (#701). Uses direct calls only (A12-safe).
#' @param fit Output of `grpreg::gBridge()` or `.fit_augmented_path_centered()`,
#'   or `NULL`.
#' @param n_expected Positive integer expected number of penalties.
#' @param max_iter Positive integer iteration cap used by the solve.
#' @return Logical scalar.
#' @keywords internal
#' @noRd
.bridge_path_complete <- function(
	fit,
	n_expected,
	max_iter = .BRIDGE_MAX_ITER
) {
	!is.null(fit) &&
		length(fit$lambda) == n_expected &&
		(is.null(fit$iter) ||
			(length(fit$iter) == n_expected &&
				all(is.finite(fit$iter)) &&
				sum(as.double(fit$iter)) < max_iter))
}

#' @title Run a short `gBridge` convergence trial on candidate penalties
#' @description Runs `grpreg::gBridge()` on `lam_trial` with `max.iter = max_iter`
#'   and `warn = FALSE` inside `tryCatch()` to verify that every penalty in
#'   `lam_trial` converges quickly without stalling or erroring (#701). Uses
#'   direct calls only (A12-safe).
#' @param X Numeric `n x p` design matrix.
#' @param y Numeric length-`n` response vector.
#' @param gamma Numeric scalar in `(0, 1)`; bridge exponent `q`.
#' @param lam_trial Positive numeric vector of penalties to test.
#' @param max_iter Positive integer iteration budget.
#' @return Logical scalar (`TRUE` iff all penalties in `lam_trial` converged
#'   with total iterations strictly below `max_iter`).
#' @keywords internal
#' @noRd
.bridge_trial_converges <- function(X, y, gamma, lam_trial, max_iter) {
	if (
		length(lam_trial) == 0L ||
			any(!is.finite(lam_trial) | lam_trial <= 0)
	) {
		return(FALSE)
	}
	fit <- tryCatch(
		grpreg::gBridge(
			X = X,
			y = y,
			gamma = gamma,
			lambda = lam_trial,
			eps = .BRIDGE_EPS,
			max.iter = max_iter,
			warn = FALSE
		),
		error = function(e) NULL
	)
	.bridge_path_complete(fit, length(lam_trial), max_iter = max_iter)
}

#' @title Prepend warm-start penalties ahead of an increasing `gBridge` grid
#' @description Prepends `.BRIDGE_WARM_START_MULTS * lam_grid[1L]` so
#'   `grpreg::gBridge()` starts near least squares before walking up `lam_grid`
#'   (#701). Uses direct calls only (A12-safe).
#' @param lam_grid Increasing positive numeric penalty grid.
#' @return List with `lambda` (extended grid) and `n_warm` (integer count of
#'   prepended warm-start penalties).
#' @keywords internal
#' @noRd
.prepend_bridge_warm_start <- function(lam_grid) {
	ws <- .BRIDGE_WARM_START_MULTS * lam_grid[1L]
	ws <- ws[is.finite(ws) & ws > 0 & ws < lam_grid[1L]]
	list(lambda = c(ws, lam_grid), n_warm = length(ws))
}

#' @title Strip prepended warm-start columns from a `gBridge` path fit
#' @description Removes the leading `n_warm` columns from `fit$beta`,
#'   `fit$lambda`, and any present per-lambda diagnostics (`df`, `deviance`,
#'   `loss`, `iter`) before penalty selection (#701). Uses direct calls only
#'   (A12-safe).
#' @param fit A `gBridge` fit list or `.fit_augmented_path_centered()` output.
#' @param n_warm Non-negative integer count of leading warm-start penalties.
#' @return Updated `fit` list with the warm-start columns removed.
#' @keywords internal
#' @noRd
.strip_bridge_warm_start <- function(fit, n_warm) {
	if (n_warm <= 0L) {
		return(fit)
	}
	keep <- seq.int(n_warm + 1L, length(fit$lambda))
	fit$beta <- fit$beta[, keep, drop = FALSE]
	fit$lambda <- fit$lambda[keep]
	for (nm in intersect(c("df", "deviance", "loss", "iter"), names(fit))) {
		fit[[nm]] <- fit[[nm]][keep]
	}
	fit
}

#' @title Strip prepended warm-start columns from a `cv.grpreg` fit
#' @description Removes the leading `n_warm` entries from `cv_fit$lambda`,
#'   `cv_fit$cve`, `cv_fit$cvse`, and `cv_fit$fit`, then recomputes `cv_fit$min`
#'   and `cv_fit$lambda.min` strictly over the returned grid (#701). Uses direct
#'   calls only (A12-safe).
#' @param cv_fit Output of `grpreg::cv.grpreg()`.
#' @param n_warm Non-negative integer count of leading warm-start penalties.
#' @return Updated `cv_fit` list.
#' @keywords internal
#' @noRd
.strip_cv_warm_start <- function(cv_fit, n_warm) {
	if (n_warm <= 0L) {
		return(cv_fit)
	}
	keep_cv <- seq.int(n_warm + 1L, length(cv_fit$lambda))
	cv_fit$lambda <- cv_fit$lambda[keep_cv]
	cv_fit$cve <- cv_fit$cve[keep_cv]
	cv_fit$cvse <- cv_fit$cvse[keep_cv]
	cv_fit$fit <- .strip_bridge_warm_start(cv_fit$fit, n_warm)
	cv_fit$min <- which.min(cv_fit$cve)
	cv_fit$lambda.min <- cv_fit$lambda[cv_fit$min]
	cv_fit
}

#' @title Resolve default `lambda.min` ratio and `nlambda` for bridge/lasso fits
#' @description Computes the effective `lambda.min` ratio, grid length
#'   `nlambda`, and `warm_start` flag on real rows `(X_real, y_real)` for paper
#'   `\eqref{opt.prob}` (#701). When `n > p` and both `lambda.min` and
#'   `lambda.max` are `NA`, anchors the smallest penalty to
#'   `.LAMBDA_GRID_NOISE_MULT * sigma_ref * sqrt(2 * log(max(p, 2)) / n) * bridge_factor`
#'   (where `bridge_factor` is `1` for `q = 1` and `(0.35^(1 - q)) / q` for
#'   `0 < q < 1`), capped above at the baseline ratio and floored at
#'   `.LAMBDA_MIN_RATIO_FLOOR`, and scales default `nlambda == 100L`
#'   proportionally with the log span up to `.LAMBDA_AUTO_NLAMBDA_MAX`. When
#'   `0 < q < 1` and noise-anchoring widens the grid, runs a short
#'   `grpreg::gBridge()` convergence trial (`.bridge_trial_converges()`, budget
#'   `.bridge_trial_max_iter(n, p)`): sets `warm_start = TRUE` if the two
#'   prepended warm-start penalties both converge; otherwise tests the widened
#'   grid's smallest penalty and keeps the unprefixed widened grid if it
#'   converges, or falls back to `base_ratio` and `as.integer(nlambda)` if
#'   neither converges. High-dimensional (`n <= p`) fits and fits with
#'   user-supplied `lambda.min` or `lambda.max` keep their baseline ratio,
#'   `as.integer(nlambda)`, and `warm_start = FALSE`.
#' @param X_real Numeric `n x p` real-row design matrix.
#' @param y_real Numeric length-`n` real-row response vector (already divided by
#'   `.bridge_response_scale(sig_eps_sq)`).
#' @param q Numeric scalar in `(0, 1]`.
#' @param lambda.max Numeric scalar or `NA`.
#' @param lambda.min Numeric scalar in `[0, 1)` or `NA`.
#' @param nlambda Positive integer.
#' @param sig_eps_sq Numeric scalar or `NA`; positive finite indicates `y_real`
#'   is already normalized to unit noise SD (`gls = TRUE`).
#' @return List with `lambda.min` (numeric ratio in `[0, 1)`), `nlambda`
#'   (positive integer), and `warm_start` (logical scalar).
#' @keywords internal
#' @noRd
.resolve_lambda_grid_defaults <- function(
	X_real,
	y_real,
	q,
	lambda.max,
	lambda.min,
	nlambda,
	sig_eps_sq
) {
	q <- as.double(q)
	n <- nrow(X_real)
	p <- ncol(X_real)
	high_dim <- n <= p
	base_ratio <- if (q == 1) {
		if (high_dim) 0.01 else 1e-4
	} else {
		if (high_dim) 0.05 else 1e-3
	}
	nlambda_int <- as.integer(nlambda)

	if (!is.na(lambda.min) || !is.na(lambda.max) || high_dim) {
		ratio_out <- if (is.na(lambda.min)) {
			base_ratio
		} else {
			as.numeric(lambda.min)
		}
		return(list(
			lambda.min = ratio_out,
			nlambda = nlambda_int,
			warm_start = FALSE
		))
	}

	lmax_auto <- if (q == 1) {
		.lasso_lambda_max(X_real, y_real)
	} else {
		.bridge_lambda_max(X_real, y_real, gamma = q)
	}

	has_noise_scale <- is.numeric(sig_eps_sq) &&
		length(sig_eps_sq) == 1L &&
		is.finite(sig_eps_sq) &&
		sig_eps_sq > 0
	sigma_ref <- if (has_noise_scale) {
		1
	} else {
		qr_x <- qr(cbind(1, X_real))
		df_ols <- n - qr_x$rank
		if (df_ols >= 1L) {
			resid_ols <- qr.resid(qr_x, y_real)
			sigma_ols <- sqrt(sum(resid_ols^2) / df_ols)
			y_sd <- stats::sd(y_real)
			if (
				is.finite(sigma_ols) &&
					is.finite(y_sd) &&
					sigma_ols > 1e-12 * y_sd
			) {
				sigma_ols
			} else {
				NA_real_
			}
		} else {
			NA_real_
		}
	}

	bridge_factor <- if (q == 1) 1 else (0.35^(1 - q)) / q
	lmax_noise <- sigma_ref * sqrt(2 * log(max(p, 2)) / n) * bridge_factor

	ratio <- if (
		is.finite(lmax_auto) &&
			lmax_auto > 0 &&
			is.finite(lmax_noise) &&
			lmax_noise > 0
	) {
		max(
			.LAMBDA_MIN_RATIO_FLOOR,
			min(base_ratio, .LAMBDA_GRID_NOISE_MULT * lmax_noise / lmax_auto)
		)
	} else {
		base_ratio
	}

	widened <- ratio < base_ratio
	warm_start <- FALSE
	if (q < 1 && widened) {
		trial_max_iter <- .bridge_trial_max_iter(n, p)
		lam_min_wide <- ratio * lmax_auto
		ws_info <- .prepend_bridge_warm_start(lam_min_wide)
		ws_only <- ws_info$lambda[seq_len(ws_info$n_warm)]
		if (
			.bridge_trial_converges(
				X = X_real,
				y = y_real,
				gamma = q,
				lam_trial = ws_only,
				max_iter = trial_max_iter
			)
		) {
			warm_start <- TRUE
		} else if (
			!.bridge_trial_converges(
				X = X_real,
				y = y_real,
				gamma = q,
				lam_trial = lam_min_wide,
				max_iter = trial_max_iter
			)
		) {
			ratio <- base_ratio
			widened <- FALSE
		}
	}
	nlambda_eff <- if (nlambda_int == 100L && widened) {
		min(
			.LAMBDA_AUTO_NLAMBDA_MAX,
			as.integer(ceiling(100 * log(ratio) / log(base_ratio)))
		)
	} else {
		nlambda_int
	}

	list(lambda.min = ratio, nlambda = nlambda_eff, warm_start = warm_start)
}

#' @title Construct an increasing log-spaced `0 < q < 1` bridge penalty grid
#' @description Matches `grpreg:::setupLambda.gBridge()` on real rows `(X, y)`
#'   using `.bridge_lambda_max()` so ridge-augmented fits use the unaugmented
#'   real-row penalty scale (#618).
#' @param X Numeric matrix; real-row design matrix.
#' @param y Numeric vector; real-row response vector.
#' @param gamma Numeric scalar in `(0, 1)`; bridge exponent `q`.
#' @param nlambda Positive integer; grid length.
#' @param lambda.max Numeric scalar or `NA`; optional largest penalty.
#' @param lambda.min Numeric scalar in `[0, 1)` or `NA`; ratio of smallest to
#'   largest penalty (`0.001` when `nrow(X) > ncol(X)`, `0.05` otherwise).
#' @return Increasing numeric vector of length `nlambda`.
#' @keywords internal
#' @noRd
.bridge_lambda_grid <- function(
	X,
	y,
	gamma,
	nlambda = 100L,
	lambda.max = NA,
	lambda.min = NA
) {
	nlambda <- as.integer(nlambda)
	gamma <- as.double(gamma)
	lmax <- if (is.na(lambda.max)) {
		.bridge_lambda_max(X = X, y = y, gamma = gamma)
	} else {
		as.numeric(lambda.max)
	}
	if (lmax == 0) {
		return(rep(0, nlambda))
	}
	lmin <- if (is.na(lambda.min)) {
		if (nrow(X) > ncol(X)) 0.001 else 0.05
	} else {
		as.numeric(lambda.min)
	}
	if (nlambda == 1L) {
		return(if (lmin == 0) 0 else lmax)
	}
	if (lmin == 0) {
		return(rev(c(
			exp(seq(log(lmax), log(0.001 * lmax), length.out = nlambda - 1L)),
			0
		)))
	}
	rev(exp(seq(log(lmax), log(lmin * lmax), length.out = nlambda)))
}

#' @title Penalty scale factor for ridge-augmented `grpreg` / `glmnet` solves
#' @description Returns `(n_real / n_aug)^(1 - q / 2)`, compensating for the
#'   `1 / n_aug` loss normalization and `sqrt(n_real / n_aug)` internal column-SD
#'   rescaling when `p` ridge rows are appended to `n_real` data rows (#618).
#' @param n_real,n_aug Positive numeric/integer row counts.
#' @param q Numeric scalar in `(0, 1]`.
#' @return Positive numeric scalar.
#' @keywords internal
#' @noRd
.ridge_penalty_scale <- function(n_real, n_aug, q) {
	(as.numeric(n_real) / as.numeric(n_aug))^(1 - as.numeric(q) / 2)
}

#' @title Fit a ridge-augmented bridge or lasso path on centered real rows
#' @description Centers `(X_real, y_real)`, zeroes both `X_real_c` and `X_ridge`
#'   on scale-invariantly constant columns (`sds_real <= 1e-12 * col_rms`),
#'   appends `(X_ridge, 0)`, solves at `lam_real * .ridge_penalty_scale()` via
#'   direct `glmnet::glmnet()` (`q == 1`) or `grpreg::gBridge()` (`0 < q < 1`),
#'   overwrites row 1 with the exact uncentered real-data intercept, and maps
#'   `fit$lambda` back onto `lam_real` (#618). Uses direct calls only (no
#'   `do.call()`) to preserve A12 reachability.
#' @param X_real Numeric `n_real x p` real-row design matrix.
#' @param y_real Numeric length-`n_real` response vector.
#' @param X_ridge Numeric `p_ridge x p` appended ridge matrix.
#' @param q Numeric scalar in `(0, 1]`.
#' @param lam_real Numeric penalty sequence on the `n_real` scale.
#' @param warn Logical; forwarded to `grpreg::gBridge()` (`0 < q < 1`).
#' @return List with dense `(p + 1) x L` `beta` and length-`L` `lambda`.
#' @keywords internal
#' @noRd
.fit_augmented_path_centered <- function(
	X_real,
	y_real,
	X_ridge,
	q,
	lam_real,
	warn = TRUE
) {
	q <- as.double(q)
	n_real <- nrow(X_real)
	p_ridge <- nrow(X_ridge)
	mu_y <- mean(y_real)
	mu_x <- colMeans(X_real)
	X_real_c <- sweep(X_real, 2L, mu_x, "-")
	y_real_c <- y_real - mu_y

	sds_real <- sqrt(colSums(X_real_c^2) / n_real)
	col_rms <- sqrt(colSums(X_real^2) / n_real)
	is_const <- sds_real <= 1e-12 * col_rms
	y_sd <- sqrt(mean(y_real_c^2))
	y_mag <- max(abs(y_real))
	if (all(is_const) || y_sd <= 1e-13 * y_mag) {
		return(.glmnet_null_path_fit(ncol(X_real), y_real, lam_real))
	}
	if (any(is_const)) {
		X_real_c[, is_const] <- 0
		X_ridge[, is_const] <- 0
	}

	X_aug <- rbind(X_real_c, X_ridge)
	y_aug <- c(y_real_c, rep(0, p_ridge))
	lam_aug <- lam_real * .ridge_penalty_scale(n_real, n_real + p_ridge, q)

	if (q == 1) {
		pad <- .glmnet_pad_x(X_aug)
		gn_fit <- glmnet::glmnet(
			x = pad$X,
			y = y_aug,
			alpha = 1,
			standardize = TRUE,
			lambda = lam_aug
		)
		fit <- .glmnet_to_path_fit(gn_fit, p_orig = pad$p_orig)
	} else {
		X_aug_c <- sweep(X_aug, 2L, colMeans(X_aug), "-")
		aug_sds <- sqrt(colSums(X_aug_c^2) / nrow(X_aug))
		if (all(aug_sds <= 1e-6)) {
			return(.glmnet_null_path_fit(ncol(X_real), y_real, lam_real))
		}
		fit <- grpreg::gBridge(
			X = X_aug,
			y = y_aug,
			gamma = q,
			lambda = lam_aug,
			eps = .BRIDGE_EPS,
			max.iter = .BRIDGE_MAX_ITER,
			warn = warn
		)
	}

	# Overwrite row 1 with the exact real-data intercept rather than keeping
	# the solver's augmented intercept `-crossprod(colMeans(X_aug), b)`.
	fit$beta[1L, ] <- mu_y -
		as.numeric(crossprod(mu_x, fit$beta[-1L, , drop = FALSE]))
	fit$lambda <- lam_real[seq_len(length(fit$lambda))]
	fit
}

#' @title Shared label-free K-fold CV for ridge-augmented bridge and lasso fits
#' @description Draws folds strictly over the `N * T` real rows, keeps all
#'   `nrow(X_ridge)` ridge rows in every centered training fold, scores
#'   out-of-fold MSE strictly on real rows, and reports `lambda` on the real-row
#'   scale (#618). Uses direct calls only (no `do.call()`) to preserve A12
#'   reachability from `.fit_band_for_family()`.
#' @param X_real Numeric `(N * T) x p` real-row design matrix.
#' @param y_real Numeric length-`(N * T)` real-row response vector.
#' @param X_ridge Numeric `p_ridge x p` ridge-augmentation block.
#' @param N,T,gamma,cv_folds,cv_seed,lambda_min_ratio,lambda.max,lambda.min,nlambda,warm_start
#'   See `.cv_grpreg_label_free()`.
#' @return List with `fit`, `lambda`, and `lambda.min`, matching
#'   `.cv_grpreg_at_min()`'s contract.
#' @keywords internal
#' @noRd
.cv_augmented_label_free <- function(
	X_real,
	y_real,
	X_ridge,
	N,
	T,
	gamma,
	cv_folds,
	cv_seed,
	lambda_min_ratio = NULL,
	lambda.max = NA,
	lambda.min = NA,
	nlambda = 100L,
	warm_start = FALSE
) {
	gamma <- as.double(gamma)
	n_real <- nrow(X_real)
	p_orig <- ncol(X_real)
	nlambda <- as.integer(nlambda)

	if (gamma == 1) {
		grid <- .prepare_lasso_lambda_grid(
			X = X_real,
			y = y_real,
			lambda.max = lambda.max,
			lambda.min = lambda.min,
			lambda_min_ratio = lambda_min_ratio,
			nlambda = nlambda
		)
		lam_real <- grid$lam_grid
		if (grid$is_null) {
			return(list(
				fit = .glmnet_null_path_fit(p_orig, y_real, lam_real),
				lambda = lam_real,
				lambda.min = lam_real[1L]
			))
		}
	} else {
		lmin_eff <- if (!is.null(lambda_min_ratio)) {
			as.numeric(lambda_min_ratio)
		} else {
			lambda.min
		}
		lam_real <- .bridge_lambda_grid(
			X = X_real,
			y = y_real,
			gamma = gamma,
			nlambda = nlambda,
			lambda.max = lambda.max,
			lambda.min = lmin_eff
		)
	}

	ord <- .cv_unit_order(X_real, N, T, y_real)

	.with_preserved_rng(cv_seed, {
		fold <- .cv_row_folds(
			n = n_real,
			N = N,
			T = T,
			K = cv_folds,
			ord = ord
		)
		uniq_folds <- sort(unique(fold))

		run_aug_cv <- function(lam_vec, n_warm) {
			if (n_warm > 0L) {
				n_exp <- length(lam_vec)
				full_fit <- tryCatch(
					.fit_augmented_path_centered(
						X_real = X_real,
						y_real = y_real,
						X_ridge = X_ridge,
						q = gamma,
						lam_real = lam_vec,
						warn = FALSE
					),
					error = function(e) NULL
				)
				if (!.bridge_path_complete(full_fit, n_exp)) {
					return(NULL)
				}
				lam <- full_fit$lambda
				fold_fits <- tryCatch(
					lapply(seq_along(uniq_folds), function(i) {
						tr <- fold != uniq_folds[i]
						.fit_augmented_path_centered(
							X_real = X_real[tr, , drop = FALSE],
							y_real = y_real[tr],
							X_ridge = X_ridge,
							q = gamma,
							lam_real = lam,
							warn = FALSE
						)
					}),
					error = function(e) NULL
				)
				if (
					is.null(fold_fits) ||
						!all(vapply(
							fold_fits,
							.bridge_path_complete,
							logical(1L),
							n_expected = n_exp
						))
				) {
					return(NULL)
				}
				full_fit <- .strip_bridge_warm_start(full_fit, n_warm)
				fold_fits <- lapply(fold_fits, .strip_bridge_warm_start, n_warm)
				return(list(
					full_fit = full_fit,
					fold_fits = fold_fits,
					min_len = n_exp - n_warm
				))
			}

			full_fit <- .fit_augmented_path_centered(
				X_real = X_real,
				y_real = y_real,
				X_ridge = X_ridge,
				q = gamma,
				lam_real = lam_vec,
				warn = TRUE
			)
			lam <- full_fit$lambda
			fold_fits <- lapply(seq_along(uniq_folds), function(i) {
				tr <- fold != uniq_folds[i]
				.fit_augmented_path_centered(
					X_real = X_real[tr, , drop = FALSE],
					y_real = y_real[tr],
					X_ridge = X_ridge,
					q = gamma,
					lam_real = lam,
					warn = FALSE
				)
			})
			min_len_raw <- min(
				length(lam),
				vapply(
					fold_fits,
					function(f) length(f$lambda),
					integer(1L)
				)
			)
			list(
				full_fit = full_fit,
				fold_fits = fold_fits,
				min_len = min_len_raw
			)
		}

		ws <- if (gamma < 1 && isTRUE(warm_start)) {
			.prepend_bridge_warm_start(lam_real)
		} else {
			list(lambda = lam_real, n_warm = 0L)
		}
		cv_run <- run_aug_cv(ws$lambda, ws$n_warm)
		if (is.null(cv_run)) {
			cv_run <- run_aug_cv(lam_real, 0L)
		}
		full_fit <- cv_run$full_fit
		fold_fits <- cv_run$fold_fits
		min_len <- cv_run$min_len
		lam <- full_fit$lambda[seq_len(min_len)]
		full_fit$lambda <- lam
		full_fit$beta <- full_fit$beta[, seq_len(min_len), drop = FALSE]

		if (gamma < 1 && min_len < nlambda) {
			warning(
				"grpreg::gBridge() truncated the CV penalty path to ",
				min_len,
				" of ",
				nlambda,
				" penalties after reaching the iteration limit (",
				.BRIDGE_MAX_ITER,
				"); larger penalties were dropped and cross-validation ",
				"may select an overly dense model. If any covariate is far ",
				"from zero (for example, a birth year), subtracting a fixed ",
				"reference value before fitting can improve convergence.",
				call. = FALSE
			)
		}

		sq_err <- matrix(NA_real_, nrow = n_real, ncol = min_len)
		for (i in seq_along(uniq_folds)) {
			te <- fold == uniq_folds[i]
			fk <- fold_fits[[i]]
			preds <- sweep(
				as.matrix(
					X_real[te, , drop = FALSE] %*%
						fk$beta[-1L, seq_len(min_len), drop = FALSE]
				),
				2L,
				as.numeric(fk$beta[1L, seq_len(min_len)]),
				"+"
			)
			sq_err[te, ] <- (y_real[te] - preds)^2
		}
		cvm <- colMeans(sq_err)
		lam_min <- lam[which.min(cvm)]
		list(fit = full_fit, lambda = lam, lambda.min = lam_min)
	})
}

#' @title Fit a `q = 1` lasso path via `glmnet`
#' @description Solves the convex `q = 1` lasso path (paper `\eqref{opt.prob}`;
#'   #617) via `glmnet::glmnet(..., alpha = 1, standardize = TRUE)` on the
#'   `my_scale()`-standardized design using an explicit penalty grid so
#'   `glmnet()` runs to the end of the grid rather than stopping early on
#'   `fdev` / `devmax` when a strong common trend dominates the response. When
#'   `n_real < nrow(X_final_scaled)` (`add_ridge = TRUE`), delegates to
#'   `.fit_augmented_path_centered()` so the penalty grid stays on the `n_real`
#'   scale (#618). Uses direct calls (no `do.call()`).
#' @param X_final_scaled Numeric matrix; scaled design matrix (optionally with
#'   appended ridge rows past `n_real`).
#' @param y_final Numeric vector; scaled response vector.
#' @param lambda.max Numeric scalar or `NA`; optional largest penalty on the
#'   scaled problem.
#' @param lambda.min Numeric scalar in `[0, 1)` or `NA`; ratio of smallest to
#'   largest penalty (`lambda.min / lambda.max`).
#' @param nlambda Integer; number of penalties requested.
#' @param n_real Integer; number of real data rows (default
#'   `nrow(X_final_scaled)`).
#' @return List with `fit` (from `.glmnet_to_path_fit()`).
#' @keywords internal
#' @noRd
.fit_lasso_glmnet_path <- function(
	X_final_scaled,
	y_final,
	lambda.max,
	lambda.min,
	nlambda,
	n_real = nrow(X_final_scaled)
) {
	if (!is.na(lambda.min) && lambda.min >= 1) {
		stop(
			"lambda.min is the ratio of the smallest to largest penalty and ",
			"must be in [0, 1); got ",
			format(lambda.min),
			".",
			call. = FALSE
		)
	}
	nlambda <- as.integer(nlambda)
	n_real <- as.integer(n_real)
	has_ridge <- n_real < nrow(X_final_scaled)
	X_real <- if (has_ridge) {
		X_final_scaled[seq_len(n_real), , drop = FALSE]
	} else {
		X_final_scaled
	}
	y_real <- if (has_ridge) y_final[seq_len(n_real)] else y_final
	# Always supply an explicit lambda grid so glmnet() does not cut the path
	# short via fdev/devmax when a strong common trend dominates the response.
	grid <- .prepare_lasso_lambda_grid(
		X = X_real,
		y = y_real,
		lambda.max = lambda.max,
		lambda.min = lambda.min,
		nlambda = nlambda
	)
	lam_grid <- grid$lam_grid

	if (grid$is_null) {
		return(list(
			fit = .glmnet_null_path_fit(ncol(X_real), y_real, lam_grid)
		))
	}

	if (has_ridge) {
		X_ridge <- X_final_scaled[
			(n_real + 1L):nrow(X_final_scaled),
			,
			drop = FALSE
		]
		return(list(
			fit = .fit_augmented_path_centered(
				X_real = X_real,
				y_real = y_real,
				X_ridge = X_ridge,
				q = 1,
				lam_real = lam_grid
			)
		))
	}

	pad <- .glmnet_pad_x(X_real)
	gn_fit <- glmnet::glmnet(
		x = pad$X,
		y = y_real,
		alpha = 1,
		standardize = TRUE,
		lambda = lam_grid
	)
	list(fit = .glmnet_to_path_fit(gn_fit, p_orig = pad$p_orig))
}

#' @title `q = 1` lasso CV with folds drawn over a label-free unit order
#' @description Runs `glmnet::cv.glmnet(..., alpha = 1, lambda = lam_grid,
#'   foldid = fold)` for `>= 3` non-degenerate folds, or an explicit K-fold
#'   `glmnet::glmnet()` loop when `length(unique(fold)) < 3L` or when any
#'   training fold is constant / orthogonal to `X`. Uses direct calls (no
#'   `do.call()`) to preserve A12 static-analysis reachability from
#'   `.fit_band_for_family()`.
#' @param X Numeric matrix; `N * T` unit-major rows (unaugmented; ridge rows
#'   are dispatched to `.cv_augmented_label_free()` by `.cv_grpreg_label_free()`).
#' @param y Numeric vector; one entry per row of `X`.
#' @param N,T Integer; number of units and periods.
#' @param cv_folds Integer; number of folds.
#' @param cv_seed Integer; seed for the fold draw.
#' @param lambda_min_ratio Optional numeric scalar in `[0, 1)`; when non-`NULL`,
#'   takes precedence over `lambda.min`.
#' @param lambda.max Numeric scalar or `NA`; optional largest penalty.
#' @param lambda.min Numeric scalar in `[0, 1)` or `NA`; ratio of smallest to
#'   largest penalty (`0.01` when `nrow(X) <= ncol(X)`, `0.0001` otherwise).
#' @param nlambda Positive integer; grid length.
#' @return List with `fit` (dense path-fit list), `lambda`, and `lambda.min`,
#'   matching `.cv_grpreg_at_min()`'s contract.
#' @keywords internal
#' @noRd
.cv_lasso_glmnet_label_free <- function(
	X,
	y,
	N,
	T,
	cv_folds,
	cv_seed,
	lambda_min_ratio = NULL,
	lambda.max = NA,
	lambda.min = NA,
	nlambda = 100L
) {
	pad <- .glmnet_pad_x(X)
	X_use <- pad$X
	p_orig <- pad$p_orig
	grid <- .prepare_lasso_lambda_grid(
		X = X,
		y = y,
		lambda.max = lambda.max,
		lambda.min = lambda.min,
		lambda_min_ratio = lambda_min_ratio,
		nlambda = nlambda
	)
	lam_grid <- grid$lam_grid

	if (grid$is_null) {
		null_fit <- .glmnet_null_path_fit(p_orig, y, lam_grid)
		return(list(
			fit = null_fit,
			lambda = lam_grid,
			lambda.min = lam_grid[1L]
		))
	}

	if (length(lam_grid) == 1L) {
		# glmnet::cv.glmnet() errors on length(lambda) < 2; a single-penalty
		# grid has only one candidate, so fit directly on the full data.
		full_gn <- glmnet::glmnet(
			x = X_use,
			y = y,
			alpha = 1,
			lambda = lam_grid,
			standardize = TRUE
		)
		full_fit <- .glmnet_to_path_fit(full_gn, p_orig = p_orig)
		return(list(
			fit = full_fit,
			lambda = full_fit$lambda,
			lambda.min = full_fit$lambda[1L]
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
				lambda = lam_grid,
				foldid = fold,
				standardize = TRUE,
				grouped = length(y) >= 3L * length(uniq_folds)
			)
			fit <- .glmnet_to_path_fit(cv_gn$glmnet.fit, p_orig = p_orig)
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
			lambda = lam_grid,
			standardize = TRUE
		)
		full_fit <- .glmnet_to_path_fit(full_gn, p_orig = p_orig)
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
				# Constant / orthogonal training fold: lasso prediction is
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
#'   When `nrow(X) > N * T` (`add_ridge = TRUE`), delegates to
#'   `.cv_augmented_label_free()` so folds and out-of-fold MSE stay strictly on
#'   the `N * T` real rows (#618). Otherwise dispatches `gamma == 1` to
#'   `.cv_lasso_glmnet_label_free()` (`glmnet` exact lasso; paper
#'   `\eqref{opt.prob}`, #617) and `0 < gamma < 1` to
#'   `grpreg::cv.grpreg(penalty = "gBridge")`, drawing folds over
#'   `.cv_unit_order()` via `.cv_row_folds()` inside
#'   `.with_preserved_rng(cv_seed, ...)` (#177, #524).
#' @param X Numeric matrix; `N * T` unit-major rows, optionally followed by
#'   ridge pseudo-rows.
#' @param y Numeric vector; one entry per row of `X`.
#' @param N,T Integer; number of units and periods.
#' @param gamma Numeric; penalty exponent `q` in `(0, 1]`.
#' @param cv_folds Integer; number of folds.
#' @param cv_seed Integer; seed for the fold draw.
#' @param lambda_min_ratio Optional numeric scalar in `[0, 1)`; when non-`NULL`,
#'   takes precedence over `lambda.min` on both `gamma == 1` and `0 < gamma < 1`.
#' @param lambda.max Numeric scalar or `NA`; optional largest penalty.
#' @param lambda.min Numeric scalar in `[0, 1)` or `NA`; ratio of smallest to
#'   largest penalty.
#' @param nlambda Positive integer; number of penalties in the grid.
#' @param warm_start Logical; when `TRUE` on `0 < gamma < 1`, prepends two
#'   smaller warm-start penalties ahead of the grid and drops them prior to CV
#'   selection (#701).
#' @return A CV fit list with `$fit`, `$lambda`, and `$lambda.min`.
#' @keywords internal
#' @noRd
.cv_grpreg_label_free <- function(
	X,
	y,
	N,
	T,
	gamma,
	cv_folds,
	cv_seed,
	lambda_min_ratio = NULL,
	lambda.max = NA,
	lambda.min = NA,
	nlambda = 100L,
	warm_start = FALSE
) {
	gamma <- as.double(gamma)
	nlambda <- as.integer(nlambda)
	nt_double <- as.numeric(N) * as.numeric(T)
	if (nrow(X) > nt_double) {
		n_real <- as.integer(nt_double)
		return(.cv_augmented_label_free(
			X_real = X[seq_len(n_real), , drop = FALSE],
			y_real = y[seq_len(n_real)],
			X_ridge = X[(n_real + 1L):nrow(X), , drop = FALSE],
			N = N,
			T = T,
			gamma = gamma,
			cv_folds = cv_folds,
			cv_seed = cv_seed,
			lambda_min_ratio = lambda_min_ratio,
			lambda.max = lambda.max,
			lambda.min = lambda.min,
			nlambda = nlambda,
			warm_start = warm_start
		))
	}
	if (gamma == 1) {
		return(.cv_lasso_glmnet_label_free(
			X = X,
			y = y,
			N = N,
			T = T,
			cv_folds = cv_folds,
			cv_seed = cv_seed,
			lambda_min_ratio = lambda_min_ratio,
			lambda.max = lambda.max,
			lambda.min = lambda.min,
			nlambda = nlambda
		))
	}
	lmin_arg <- if (!is.null(lambda_min_ratio)) {
		as.numeric(lambda_min_ratio)
	} else if (!is.na(lambda.min)) {
		as.numeric(lambda.min)
	} else if (nrow(X) > ncol(X)) {
		0.001
	} else {
		0.05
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
		# Direct calls (no do.call()) preserve A12 static-analysis reachability.
		cv_fit <- if (isTRUE(warm_start)) {
			lam_grid <- .bridge_lambda_grid(
				X = X,
				y = y,
				gamma = gamma,
				nlambda = nlambda,
				lambda.max = lambda.max,
				lambda.min = lmin_arg
			)
			ws <- .prepend_bridge_warm_start(lam_grid)
			fit_ws <- if (ws$n_warm > 0L) {
				tryCatch(
					grpreg::cv.grpreg(
						X = X,
						y = y,
						penalty = "gBridge",
						gamma = gamma,
						fold = fold,
						lambda = ws$lambda,
						eps = .BRIDGE_EPS,
						max.iter = .BRIDGE_MAX_ITER,
						warn = FALSE
					),
					error = function(e) NULL
				)
			} else {
				NULL
			}
			if (
				ws$n_warm > 0L &&
					!is.null(fit_ws) &&
					length(fit_ws$lambda) == length(ws$lambda) &&
					.bridge_path_complete(fit_ws$fit, length(ws$lambda))
			) {
				.strip_cv_warm_start(fit_ws, ws$n_warm)
			} else {
				grpreg::cv.grpreg(
					X = X,
					y = y,
					penalty = "gBridge",
					gamma = gamma,
					fold = fold,
					lambda = lam_grid,
					eps = .BRIDGE_EPS,
					max.iter = .BRIDGE_MAX_ITER
				)
			}
		} else if (is.na(lambda.max)) {
			grpreg::cv.grpreg(
				X = X,
				y = y,
				penalty = "gBridge",
				gamma = gamma,
				fold = fold,
				lambda.min = lmin_arg,
				nlambda = nlambda,
				eps = .BRIDGE_EPS,
				max.iter = .BRIDGE_MAX_ITER
			)
		} else {
			grpreg::cv.grpreg(
				X = X,
				y = y,
				penalty = "gBridge",
				gamma = gamma,
				fold = fold,
				lambda.max = as.numeric(lambda.max),
				lambda.min = lmin_arg,
				nlambda = nlambda,
				eps = .BRIDGE_EPS,
				max.iter = .BRIDGE_MAX_ITER
			)
		}
		if (length(cv_fit$lambda) < nlambda) {
			warning(
				"grpreg::cv.grpreg() truncated the penalty path to ",
				length(cv_fit$lambda),
				" of ",
				nlambda,
				" penalties after reaching the iteration limit (",
				.BRIDGE_MAX_ITER,
				"); larger penalties were dropped and cross-validation ",
				"may select an overly dense model. If any covariate is far ",
				"from zero (for example, a birth year), subtracting a fixed ",
				"reference value before fitting can improve convergence.",
				call. = FALSE
			)
		}
		cv_fit
	})
}

#' @title Column index of CV-selected lambda.min (exact match, guarded fallback)
#' @description Maps a CV fit's `lambda.min` to its column index in
#'   `cv_fit$fit$lambda` for both `getBetaCV()` and `.fit_q1_nuisance()`
#'   (#401). `cv.grpreg()`, `.cv_lasso_glmnet_label_free()`, and
#'   `.cv_augmented_label_free()` select `lambda.min` directly from
#'   `fit$lambda`, so `length(lam_idx) != 1L` occurs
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
#' (`0 < q < 1`) with optional `lambda.max` / `lambda.min`, keeping
#' ridge-augmented fits (`n_real < nrow(X_final_scaled)`) on the real-row
#' penalty scale (#618).
#' @keywords internal
#' @noRd
.fit_bridge_with_lambda_path <- function(
	X_final_scaled,
	y_final,
	q,
	lambda.max,
	lambda.min,
	nlambda,
	verbose,
	n_real = nrow(X_final_scaled),
	warm_start = FALSE
) {
	q <- as.double(q)
	n_real <- as.integer(n_real)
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
			nlambda = nlambda,
			n_real = n_real
		)
		if (verbose) {
			message("Done! Time for estimation:")
			message(Sys.time() - t0)
		}
		return(out)
	}

	if (n_real < nrow(X_final_scaled)) {
		X_real <- X_final_scaled[seq_len(n_real), , drop = FALSE]
		y_real <- y_final[seq_len(n_real)]
		X_ridge <- X_final_scaled[
			(n_real + 1L):nrow(X_final_scaled),
			,
			drop = FALSE
		]
		lam_real <- .bridge_lambda_grid(
			X = X_real,
			y = y_real,
			gamma = q,
			nlambda = nlambda,
			lambda.max = lambda.max,
			lambda.min = lambda.min
		)
		ws <- if (isTRUE(warm_start)) {
			.prepend_bridge_warm_start(lam_real)
		} else {
			list(lambda = lam_real, n_warm = 0L)
		}
		fit_ws <- if (ws$n_warm > 0L) {
			tryCatch(
				.fit_augmented_path_centered(
					X_real = X_real,
					y_real = y_real,
					X_ridge = X_ridge,
					q = q,
					lam_real = ws$lambda,
					warn = FALSE
				),
				error = function(e) NULL
			)
		} else {
			NULL
		}
		fit <- if (
			ws$n_warm > 0L && .bridge_path_complete(fit_ws, length(ws$lambda))
		) {
			.strip_bridge_warm_start(fit_ws, ws$n_warm)
		} else {
			.fit_augmented_path_centered(
				X_real = X_real,
				y_real = y_real,
				X_ridge = X_ridge,
				q = q,
				lam_real = lam_real,
				warn = TRUE
			)
		}
	} else if (isTRUE(warm_start)) {
		lam_grid <- .bridge_lambda_grid(
			X = X_final_scaled,
			y = y_final,
			gamma = q,
			nlambda = nlambda,
			lambda.max = lambda.max,
			lambda.min = lambda.min
		)
		ws <- .prepend_bridge_warm_start(lam_grid)
		fit_ws <- if (ws$n_warm > 0L) {
			tryCatch(
				grpreg::gBridge(
					X = X_final_scaled,
					y = y_final,
					gamma = q,
					lambda = ws$lambda,
					eps = .BRIDGE_EPS,
					max.iter = .BRIDGE_MAX_ITER,
					warn = FALSE
				),
				error = function(e) NULL
			)
		} else {
			NULL
		}
		fit <- if (
			ws$n_warm > 0L && .bridge_path_complete(fit_ws, length(ws$lambda))
		) {
			.strip_bridge_warm_start(fit_ws, ws$n_warm)
		} else {
			grpreg::gBridge(
				X = X_final_scaled,
				y = y_final,
				gamma = q,
				lambda = lam_grid,
				eps = .BRIDGE_EPS,
				max.iter = .BRIDGE_MAX_ITER
			)
		}
	} else {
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
	}
	if (length(fit$lambda) < nlambda) {
		warning(
			"grpreg::gBridge() truncated the penalty path to ",
			length(fit$lambda),
			" of ",
			nlambda,
			" penalties after reaching the iteration limit (",
			.BRIDGE_MAX_ITER,
			"); larger penalties were dropped and BIC may select an ",
			"overly dense model. If any covariate is far from zero (for ",
			"example, a birth year), subtracting a fixed reference value ",
			"before fitting can improve convergence.",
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
#' rescales `lambda.max`, resolves noise-anchored `n > p` grid defaults via
#' `.resolve_lambda_grid_defaults()`, forwards `lambda.max`, `lambda.min`, and
#' `nlambda` to both BIC and CV routes, converts `theta_hat`, `fit$lambda`,
#' and lambda diagnostics back to original units, and warns on `n > p` when
#' `lambda_star` hits `lambda.min > 0` (#701).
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
		if (!is.finite(lambda.max) || lambda.max <= 0) {
			stop(
				"lambda.max underflowed or overflowed after response-scale normalization; supply a value closer to the data scale.",
				call. = FALSE
			)
		}
	}

	n_real <- as.integer(as.numeric(N) * as.numeric(T))
	X_real <- if (nrow(X_final_scaled) > n_real) {
		X_final_scaled[seq_len(n_real), , drop = FALSE]
	} else {
		X_final_scaled
	}
	y_real <- if (length(y_final) > n_real) {
		y_final[seq_len(n_real)]
	} else {
		y_final
	}
	grid_cfg <- .resolve_lambda_grid_defaults(
		X_real = X_real,
		y_real = y_real,
		q = q,
		lambda.max = lambda.max,
		lambda.min = lambda.min,
		nlambda = nlambda,
		sig_eps_sq = sig_eps_sq
	)
	lambda.min_eff <- grid_cfg$lambda.min
	nlambda_eff <- grid_cfg$nlambda
	warm_start_eff <- isTRUE(grid_cfg$warm_start)

	if (lambda_selection == "bic") {
		bridge_fit <- .fit_bridge_with_lambda_path(
			X_final_scaled = X_final_scaled,
			y_final = y_final,
			q = q,
			lambda.max = lambda.max,
			lambda.min = lambda.min_eff,
			nlambda = nlambda_eff,
			verbose = verbose,
			n_real = n_real,
			warm_start = warm_start_eff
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
			cv_seed = cv_seed,
			lambda.max = lambda.max,
			lambda.min = lambda.min_eff,
			nlambda = nlambda_eff,
			warm_start = warm_start_eff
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
	if (
		n_real > p &&
			length(fit$lambda) > 1L &&
			is.finite(diag$lambda.min) &&
			diag$lambda.min > 0 &&
			isTRUE(fit$lambda[res$lambda_star_ind] == diag$lambda.min)
	) {
		advice <- if (is.na(lambda.min) && is.na(lambda.max)) {
			"If the grid appears too narrow, consider refitting with a smaller lambda.min ratio and larger nlambda."
		} else {
			"Treatment-effect estimates may be over-shrunk; consider refitting with a smaller lambda.min ratio and larger nlambda."
		}
		warning(
			"Selected lambda_star equals the smallest penalty on the grid ",
			"(smallest penalty = ",
			format(diag$lambda.min),
			", ratio = ",
			format(diag$lambda.min / diag$lambda.max),
			"). ",
			advice,
			call. = FALSE
		)
	}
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
