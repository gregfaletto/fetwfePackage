# Variance-component estimation, GLS whitening, ridge-row augmentation, and
# Gram inversion.

#' @title Block-apply equicorrelated GLS whitening to a matrix
#' @description Computes `A = sqrt(sig_eps_sq) * Omega^(-1/2)` for
#'   equicorrelated `Omega = sig_eps_sq * I_T + sig_eps_c_sq * J_T` and
#'   applies `(I_N kron A)` to an `(N * T) x ncol(M)` matrix in canonical
#'   `(unit, time)` row order, preserving 2D matrix shape even for 1 column.
#' @param M Numeric matrix with `N * T` rows.
#' @param sig_eps_sq,sig_eps_c_sq Positive / non-negative variance components.
#' @param N,T Integers; units and time periods.
#' @return Numeric `(N * T) x ncol(M)` matrix.
#' @keywords internal
#' @noRd
.gls_whiten_matrix <- function(M, sig_eps_sq, sig_eps_c_sq, N, T) {
	stopifnot(is.matrix(M), nrow(M) == N * T)
	J_over_T <- matrix(1 / T, nrow = T, ncol = T)
	Omega_sqrt_inv <- (1 / sqrt(sig_eps_sq)) *
		(diag(T) - J_over_T) +
		(1 / sqrt(sig_eps_sq + T * sig_eps_c_sq)) * J_over_T
	A <- sqrt(sig_eps_sq) * Omega_sqrt_inv
	matrix(
		A %*% matrix(M, nrow = T),
		nrow = N * T,
		ncol = ncol(M)
	)
}

#' @title Post-fit Zou-Hastie ridge un-shrink factor
#' @description Returns the multiplicative un-shrink factor matching
#'   `my_scale()`'s unit-variance (`||x_j||_2^2 = N * T - 1`) scaling when
#'   `add_ridge = TRUE` (`1 + lambda_ridge / (N * T - 1)`), or `1` otherwise.
#' @param add_ridge Logical; whether ridge rows were appended.
#' @param lambda_ridge Numeric scalar or `NA`; ridge penalty weight.
#' @param N,T Integers; units and time periods.
#' @return Positive numeric scalar.
#' @keywords internal
#' @noRd
.ridge_unshrink_factor <- function(add_ridge, lambda_ridge, N, T) {
	if (!isTRUE(add_ridge) || is.na(lambda_ridge)) {
		return(1)
	}
	denom <- as.numeric(N) * as.numeric(T) - 1
	stopifnot(is.finite(denom), denom > 0)
	1 + as.numeric(lambda_ridge) / denom
}

#' @title Estimate variance components and apply GLS whitening
#' @description If `sig_eps_sq` or `sig_eps_c_sq` is NA, estimate both jointly
#'   via `estOmegaSqrtInv()` (warning when only one was supplied), build
#'   `Omega^(-1/2)`, and apply the Kronecker GLS transform to `y` and `X_mod`.
#' @param y Numeric vector of length `N*T`; raw response.
#' @param X_ints Numeric matrix used by REML when variance components are NA.
#' @param X_mod Numeric matrix to GLS-transform.
#' @param sig_eps_sq,sig_eps_c_sq Numeric or NA; row-level / unit-level
#'   variance components.
#' @param N,T,p Integers; units, time periods, design columns.
#' @param verbose Logical; if TRUE, print timing messages.
#' @return List with `y_gls`, `X_gls`, `sig_eps_sq`, `sig_eps_c_sq`.
#' @keywords internal
#' @noRd
.estimate_variance_and_gls <- function(
	y,
	X_ints,
	X_mod,
	sig_eps_sq,
	sig_eps_c_sq,
	N,
	T,
	p,
	verbose
) {
	if (verbose) {
		message("Getting omega sqrt inverse estimate...")
		t0 <- Sys.time()
	}

	if (is.na(sig_eps_sq) | is.na(sig_eps_c_sq)) {
		if (xor(is.na(sig_eps_sq), is.na(sig_eps_c_sq))) {
			supplied <- if (is.na(sig_eps_sq)) {
				sprintf("sig_eps_c_sq = %g", sig_eps_c_sq)
			} else {
				sprintf("sig_eps_sq = %g", sig_eps_sq)
			}
			warning(
				"Only one of `sig_eps_sq` / `sig_eps_c_sq` was supplied (",
				supplied,
				"); the two noise variances are estimated jointly (REML), so the ",
				"supplied value is ignored and both are re-estimated. Supply both ",
				"(or neither) to control the noise variances.",
				call. = FALSE
			)
		}
		omega_res <- estOmegaSqrtInv(
			y,
			X_ints,
			N = N,
			T = T,
			p = p
		)

		sig_eps_sq <- omega_res$sig_eps_sq
		sig_eps_c_sq <- omega_res$sig_eps_c_sq

		rm(omega_res)

		# REML can return 0 when the design fits the response exactly.
		if (!is.na(sig_eps_sq) && sig_eps_sq <= 0) {
			stop(
				"The estimated noise variance `sig_eps_sq` is 0, so the GLS ",
				"weights are undefined. The design matrix fits the response ",
				"exactly, for example because the response varies only by ",
				"period. Supply both `sig_eps_sq` and `sig_eps_c_sq` to fit it ",
				"anyway.",
				call. = FALSE
			)
		}

		if (verbose) {
			message("Done! Time to estimate noise variances:")
			message(Sys.time() - t0)
			t0 <- Sys.time()
		}
	}

	stopifnot(!is.na(sig_eps_sq) & !is.na(sig_eps_c_sq))

	# Block-apply (I_N kron A) via `.gls_whiten_matrix()` without forming the
	# (N*T) x (N*T) Kronecker matrix. Keep `y_gls` as an (N*T) x 1 matrix so
	# reference fixtures built against the explicit-Kronecker shape stay valid.
	stopifnot(length(y) == N * T)
	stopifnot(nrow(X_mod) == N * T)
	y_gls <- .gls_whiten_matrix(
		matrix(y, nrow = N * T, ncol = 1L),
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		N = N,
		T = T
	)
	if (verbose) {
		message("Time to get sqrt inverse matrix:")
		message(Sys.time() - t0)
	}
	X_gls <- .gls_whiten_matrix(
		X_mod,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		N = N,
		T = T
	)

	stopifnot(ncol(X_gls) == p)

	list(
		y_gls = y_gls,
		X_gls = X_gls,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq
	)
}

#' @title Append ridge-augmentation rows to the scaled design
#' @description When `add_ridge = TRUE`, appends `sqrt(lambda_ridge) * mat` rows
#'   to `X_scaled` and zeros to `y_gls`, penalizing
#'   `lambda_ridge * ||S_beta %*% beta||_2^2` on the standardized `Z` basis
#'   (paper Section `sec:ridge_extension`, Eq. `elastic.net.1`; #671):
#'   `diag(scale_beta) %*% D_inverse %*% diag(1 / scale_theta)` for FETWFE and
#'   `diag(p)` for un-fused estimators. When `add_ridge = FALSE`, returns inputs
#'   unchanged with `lambda_ridge = NA`.
#' @param X_scaled Numeric matrix; scaled, GLS-transformed design.
#' @param y_gls Numeric vector; GLS-transformed response.
#' @param p Integer; column count of `X_scaled`.
#' @param add_ridge Logical.
#' @param is_fetwfe Logical; selects standardized-beta fusion inverse vs identity.
#' @param first_inds,T,G,d,num_treats Forwarded to
#'   `genFullInvFusionTransformMat()` when `add_ridge && is_fetwfe`.
#' @param N Integer; number of units.
#' @param fusion_structure Character; `"cohort"` or `"event_study"`.
#' @param d_inv_treat Optional `num_treats x num_treats` user-supplied inverted
#'   treatment-effect fusion block. Default `NULL`.
#' @param scale_beta,scale_theta Optional length-`p` finite numeric vectors of
#'   column SDs for the un-fused (`scale_beta >= 0`, zero on constant columns)
#'   and fused (`scale_theta > 0`, `my_scale()` `"scaled:scale"`) GLS designs;
#'   required when `add_ridge && is_fetwfe`.
#' @return List with `X_scaled`, `y_final`, and `lambda_ridge`.
#' @keywords internal
#' @noRd
.append_ridge_rows <- function(
	X_scaled,
	y_gls,
	p,
	add_ridge,
	is_fetwfe,
	first_inds,
	T,
	G,
	d,
	num_treats,
	N,
	fusion_structure = "cohort",
	d_inv_treat = NULL,
	scale_beta = NULL,
	scale_theta = NULL
) {
	if (!add_ridge) {
		return(list(
			X_scaled = X_scaled,
			y_final = y_gls,
			lambda_ridge = as.numeric(NA)
		))
	}

	mat_to_multiply <- diag(p)

	if (is_fetwfe) {
		stopifnot(
			!is.null(scale_beta),
			!is.null(scale_theta),
			length(scale_beta) == p,
			length(scale_theta) == p,
			all(is.finite(scale_beta)),
			all(scale_beta >= 0),
			all(is.finite(scale_theta)),
			all(scale_theta > 0)
		)
		D_inverse <- genFullInvFusionTransformMat(
			first_inds = first_inds,
			T = T,
			G = G,
			d = d,
			num_treats = num_treats,
			fusion_structure = fusion_structure,
			d_inv_treat = d_inv_treat
		)

		stopifnot(ncol(D_inverse) == p)
		stopifnot(nrow(D_inverse) == p)

		# Standardized-beta ridge penalty `lambda_ridge * ||S_beta beta||_2^2`
		# expressed in `theta_scaled = S_theta theta` coordinates (paper
		# Section `sec:ridge_extension`, Eq. `elastic.net.1`; #671).
		mat_to_multiply <- sweep(
			sweep(D_inverse, 1L, scale_beta, "*"),
			2L,
			scale_theta,
			"/"
		)
	}

	# Unit-free (#428): `my_scale()` gives unit-variance columns, so
	# `lambda_ridge * ||S_beta beta||_2^2` is in squared-response units when
	# `lambda_ridge` carries no units of its own.
	lambda_ridge <- 1e-5 * sqrt(p / (N * T))
	stopifnot(is.finite(lambda_ridge), lambda_ridge > 0)

	X_scaled <- rbind(
		X_scaled,
		sqrt(lambda_ridge) * mat_to_multiply
	)
	y_final <- c(y_gls, rep(0, p))

	stopifnot(length(y_final) == N * T + p)
	stopifnot(nrow(X_scaled) == N * T + p)

	list(
		X_scaled = X_scaled,
		y_final = y_final,
		lambda_ridge = lambda_ridge
	)
}


# Shared message when the selected-support Gram matrix is singular: used by
# `getGramInv()` (`warning()`, degrading SEs to `NA`), and by
# `.assemble_cluster_robust_sandwich()` and `.compute_cluster_robust_sandwich()`
# (`stop()` under `on_singular = "stop"` or `warning()` returning `NULL` under
# `on_singular = "degrade"`). Editing this string changes all of them. Not for
# `.build_regression_if()` or `.SINGULAR_GRAM_ANALYTIC_STOP_MSG`
# (`R/simultaneous_cis.R`).

.SINGULAR_GRAM_NO_SE_MSG <- paste0(
	"Gram matrix corresponding to selected features is not invertible. ",
	"Assumptions needed for inference are not satisfied. Standard errors ",
	"will not be calculated."
)

#' @title Compute Inverse of Gram Matrix for Selected Features
#' @description Inverts the centered Gram matrix on the selected features and
#'   returns its selected-treatment-effect submatrix, or `list(gram_inv = NA,
#'   calc_ses = FALSE)` with a warning if singular.
#' @param N,T Integers; units and time periods.
#' @param X_final Numeric `N*T x p_model` design matrix.
#' @param treat_inds Integer vector of treatment-effect column indices.
#' @param num_treats Integer; `length(treat_inds)`.
#' @param calc_ses Logical; returned unchanged unless the Gram is singular.
#' @param sel_feat_inds Integer vector of selected column indices, or `NA` for
#'   all columns.
#' @param sel_treat_inds_shifted Integer vector of selected treatment indices
#'   within the treatment block (for dimension checks), or `NA`.
#' @return List with `gram_inv` (matrix or `NA`) and `calc_ses` (logical).
#' @keywords internal
#' @noRd
getGramInv <- function(
	N,
	T,
	X_final,
	treat_inds,
	num_treats,
	calc_ses,
	sel_feat_inds = NA,
	sel_treat_inds_shifted = NA
) {
	stopifnot(nrow(X_final) == N * T)
	if (any(!is.na(sel_feat_inds))) {
		X_sel <- X_final[, sel_feat_inds, drop = FALSE]
		p_sel <- length(sel_feat_inds)
	} else {
		X_sel <- X_final
		p_sel <- ncol(X_final)
	}

	stopifnot(length(treat_inds) == num_treats)

	# Centering X_sel even when estimating via OLS is harmless. The scales cancel
	# below; without them, the guard would depend on the units of the columns.
	X_sel_scaled <- my_scale(X_sel)
	col_scales <- attr(X_sel_scaled, "scaled:scale")

	gram <- crossprod(X_sel_scaled) / (N * T)

	stopifnot(nrow(gram) == p_sel)
	stopifnot(ncol(gram) == p_sel)

	gram_eigvals <- eigen(gram, symmetric = TRUE, only.values = TRUE)$values
	min_gram_eigen <- min(gram_eigvals)
	max_gram_eigen <- max(gram_eigvals)

	# Relative eigenvalue guard (solve() fails on reciprocal condition number);
	# tryCatch below backstops residual near-singular cases. Rounding in the Gram
	# can hide a redundant column from the eigenvalues, above all in large panels.
	# So the guard also requires the rank at which lm.fit() keeps every column. The
	# slow qr() runs only if the eigenvalue ratio is below 1e-8. A column that
	# lm.fit() drops leaves at most 1e-14 plus the rounding error.
	if (
		min_gram_eigen <
			max(dim(gram)) * .Machine$double.eps * max_gram_eigen ||
			(min_gram_eigen < 1e-8 * max_gram_eigen &&
				qr(cbind(1, X_sel_scaled))$rank <= p_sel)
	) {
		warning(.SINGULAR_GRAM_NO_SE_MSG)
		return(list(gram_inv = NA, calc_ses = FALSE))
	}

	gram_inv <- tryCatch(solve(gram), error = function(e) NULL)
	if (is.null(gram_inv)) {
		warning(.SINGULAR_GRAM_NO_SE_MSG)
		return(list(gram_inv = NA, calc_ses = FALSE))
	}
	gram_inv <- gram_inv / tcrossprod(col_scales)

	if (any(!is.na(sel_feat_inds))) {
		sel_treat_inds <- sel_feat_inds %in% treat_inds
		stopifnot(sum(sel_treat_inds) <= length(sel_feat_inds))
		stopifnot(length(sel_treat_inds) == length(sel_feat_inds))
	} else {
		sel_treat_inds <- rep(FALSE, p_sel)
		sel_treat_inds[treat_inds] <- TRUE
	}

	stopifnot(is.logical(sel_treat_inds))
	stopifnot(sum(sel_treat_inds) <= num_treats)
	stopifnot(length(sel_treat_inds) == p_sel)
	stopifnot(nrow(gram_inv) == ncol(gram_inv))

	stopifnot(all(!is.na(gram_inv)))

	# Keep 2D shape when only one treatment feature is selected so nrow()/ncol()
	# checks below do not compare against NULL.
	gram_inv <- gram_inv[sel_treat_inds, sel_treat_inds, drop = FALSE]

	stopifnot(nrow(gram_inv) <= num_treats)
	stopifnot(nrow(gram_inv) == ncol(gram_inv))

	if (any(!is.na(sel_treat_inds_shifted))) {
		stopifnot(nrow(gram_inv) == length(sel_treat_inds_shifted))
		if (any(!is.na(sel_feat_inds))) {
			stopifnot(nrow(gram_inv) <= length(sel_feat_inds))
		}
	}

	return(list(gram_inv = gram_inv, calc_ses = calc_ses))
}


#' @title Remove High Levels of Covariates from the Design
#' @description Subtracts from each covariate with a high level its value
#'   closest to 0, in its main effect and in its interactions with the cohort
#'   and period dummies. Without this, `lme4::lmer()` can drop columns of a
#'   covariate that varies very little compared with its level, because they are
#'   almost multiples of the intercept or of a dummy (#730). The REML estimates
#'   don't change, because the columns still span the same space together with
#'   the intercept. The treatment interactions are centered already
#'   (`genTreatInts()`).
#' @param X_ints Numeric design matrix from `genXintsData()`.
#' @param G,T,d Integers; treated cohorts, time periods, and covariates.
#' @return `X_ints` with the shifted columns.
#' @keywords internal
#' @noRd
.remove_covariate_levels <- function(X_ints, G, T, d) {
	n_dummies <- G + T - 1
	covariates <- X_ints[, n_dummies + seq_len(d), drop = FALSE]
	lowest <- apply(covariates, 2, min)
	highest <- apply(covariates, 2, max)
	level <- pmax(lowest, 0) + pmin(highest, 0)
	# Removing the level makes rounding error a larger share of the columns, and
	# lmer() could then keep a column that it should drop. Constant covariates and
	# lower levels therefore stay as they are.
	low <- abs(level) < 30 * (highest - lowest)
	level[low | .const_cols(covariates)] <- 0

	# genXintsData() puts the main effects first, then the `d` interactions of
	# each dummy.
	cols <- seq_len(.base_cols(G, T, d))[-seq_len(n_dummies)]
	dummies <- cbind(1, X_ints[, seq_len(n_dummies)])
	X_ints[, cols] <- X_ints[, cols] - kronecker(dummies, t(level))
	X_ints
}


#' @title Estimate Noise Variance Components by REML
#' @description Estimates `sig_eps_sq` and `sig_eps_c_sq` via REML on
#'   `y ~ X + (1 | unit)` using `lme4::lmer()`, matching the equicorrelated
#'   covariance `Omega = sig_eps_sq * I_T + sig_eps_c_sq * 1_T 1_T'`.
#' @param y Numeric vector of length `N*T` in canonical `(unit, time)` order.
#' @param X_ints Numeric `N*T x p` design matrix.
#' @param N,T,p Integers; units, time periods, and columns of `X_ints`.
#' @return List with `sig_eps_sq` and `sig_eps_c_sq`.
#' @references Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015).
#'   Fitting Linear Mixed-Effects Models Using lme4. *Journal of Statistical
#'   Software*, 67(1), 1-48. \doi{10.18637/jss.v067.i01}.
#'
#'   Patterson, H. D., & Thompson, R. (1971). Recovery of inter-block
#'   information when block sizes are unequal. *Biometrika*, 58(3),
#'   545-554.
#'
#'   Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S
#'   and S-PLUS*. Springer.
#' @keywords internal
#' @noRd
estOmegaSqrtInv <- function(y, X_ints, N, T, p) {
	if (N * (T - 1) - p <= 0) {
		stop(
			"Not enough units available to estimate the noise variance (REML needs ",
			"p < N(T - 1)). Supply both `sig_eps_sq` and `sig_eps_c_sq` to skip the ",
			"REML step, or, for a fetwfe() fit, re-fit with `gls = FALSE` to skip ",
			"variance-component estimation entirely (see ?fetwfe).",
			call. = FALSE
		)
	}
	stopifnot(N > 1)

	if (!requireNamespace("lme4", quietly = TRUE)) {
		stop(
			"Variance-component estimation requires the 'lme4' package. ",
			"Install it via install.packages('lme4'), or supply ",
			"`sig_eps_sq` and `sig_eps_c_sq` directly to the estimator.",
			call. = FALSE
		)
	}

	# Rows arrive in canonical (unit, time) order from prepXints().
	unit_id <- factor(rep(seq_len(N), each = T))

	# Rename columns so the formula parser does not choke on `:`, `*`, `(`.
	X_named <- X_ints
	colnames(X_named) <- paste0("Xcol_", seq_len(p))
	df <- data.frame(
		y_resp = y,
		unit = unit_id,
		X_named,
		check.names = FALSE
	)
	rhs <- paste0("Xcol_", seq_len(p), collapse = " + ")
	fmla <- stats::as.formula(paste0("y_resp ~ ", rhs, " + (1 | unit)"))

	# Suppress expected lme4 scale warnings (0/1 dummies + arbitrary covariates)
	# and rank-deficiency messages (aliased columns dropped automatically).
	fit <- tryCatch(
		suppressWarnings(suppressMessages(
			lme4::lmer(fmla, data = df, REML = TRUE)
		)),
		error = function(e) {
			stop(
				"lme4::lmer failed to fit the variance-component model: ",
				conditionMessage(e),
				".\nConsider supplying `sig_eps_sq` and `sig_eps_c_sq` ",
				"directly to the estimator.",
				call. = FALSE
			)
		}
	)

	vc <- lme4::VarCorr(fit)
	sigma_c_sq_hat <- as.numeric(vc$unit[1, 1])
	sigma_hat_sq <- as.numeric(attr(vc, "sc"))^2

	return(list(
		sig_eps_sq = sigma_hat_sq,
		sig_eps_c_sq = sigma_c_sq_hat
	))
}
