# Variance from the estimated cohort covariate means: Eqs. `omega.def`,
# `varphi.def`, `v.mu.def`, `v.mu.est.def`; Lemma `lem.cohort.centering`.

#' Weights that an effect places on the cohort-time cells
#'
#' @description
#' `omega_hat = Z_cell' X_S (X_S' X_S)^{-1} alpha` (Eq. `v.mu.est.def`), as a
#' matrix that multiplies `alpha` from the left. `Z_cell` holds the whitened
#' treatment dummies and `X_S` the centered selected columns of `X_final`. The
#' code also scales these columns, and the scales cancel. Without selection every
#' cell is a column of the design and the matrix is the identity.
#' @param X_ints,X_final `N*T`-row raw and GLS-weighted designs.
#' @param treat_inds Integer; treatment-dummy columns of `X_ints`.
#' @param sel_feat_inds Integer; selected columns of `X_final`, or `NA` / `NULL`
#'   for all of them.
#' @param sig_eps_sq,sig_eps_c_sq Numeric variance components.
#' @param N,T Integers.
#' @return A `length(treat_inds)` x (number of selected treatment coefficients)
#'   matrix.
#' @keywords internal
#' @noRd
.cell_weight_map <- function(
	X_ints,
	X_final,
	treat_inds,
	sel_feat_inds,
	sig_eps_sq,
	sig_eps_c_sq,
	N,
	T
) {
	if (is.null(sel_feat_inds) || anyNA(sel_feat_inds)) {
		return(diag(length(treat_inds)))
	}
	is_treat <- sel_feat_inds %in% treat_inds
	if (!any(is_treat)) {
		return(matrix(0, length(treat_inds), 0L))
	}
	X_S <- my_scale(X_final[, sel_feat_inds, drop = FALSE])
	n <- nrow(X_S)
	alpha <- diag(length(sel_feat_inds))[, is_treat, drop = FALSE] /
		attr(X_S, "scaled:scale")
	cells <- .gls_whiten_matrix(
		X_ints[, treat_inds, drop = FALSE],
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		N = N,
		T = T
	)
	crossprod(cells, X_S %*% solve(crossprod(X_S) / n, alpha)) / n
}

#' Per-unit contributions of the estimated cohort covariate means
#'
#' @description
#' The treatment interactions are centered at each cohort's sample means, so an
#' estimated effect moves with `sum_g (Xbar_g - mu_g)' phi_g`,
#' `phi_g = sum_t omega_gt rho_gt` (Eq. `varphi.def`). Row `i` holds the
#' estimated contribution `(X_i - Xbar_g)' phi_hat_g / N_g` of a unit in cohort
#' `g`, times `sqrt(N_g / (N_g - 1))`. Column sums of squares estimate the
#' variance (Eq. `v.mu.est.def` divided by `N*T`). Never-treated units and
#' cohorts with one unit contribute 0.
#' @param X_ints `N*T`-row raw design in `(unit, time)` order.
#' @param beta_int Numeric; coefficients of the treatment-covariate interactions.
#' @param treat_int_inds Integer or `NULL`; their columns in `X_ints`.
#' @param omega Numeric matrix; cells in rows, effects in columns.
#' @param N,T,G Integers.
#' @return An `N` x `ncol(omega)` matrix.
#' @keywords internal
#' @noRd
.cohort_mean_if <- function(X_ints, beta_int, treat_int_inds, omega, N, T, G) {
	if (length(treat_int_inds) == 0L) {
		return(matrix(0, N, ncol(omega)))
	}
	d <- length(treat_int_inds) / nrow(omega)
	stopifnot(d == round(d), length(beta_int) == length(treat_int_inds))
	loadings <- beta_int *
		omega[rep(seq_len(nrow(omega)), each = d), , drop = FALSE]
	shift <- rowsum(
		X_ints[, treat_int_inds, drop = FALSE] %*% loadings,
		group = rep(seq_len(N), each = T),
		reorder = FALSE
	)
	cohort <- X_ints[seq(1L, N * T, by = T), seq_len(G), drop = FALSE]
	N_g <- as.numeric(cohort %*% colSums(cohort))
	out <- shift / sqrt(pmax(N_g * (N_g - 1), 1))
	dimnames(out) <- NULL
	out
}

#' Per-unit cohort-mean contributions of the selected treatment coefficients
#'
#' @description
#' `.cohort_mean_if()` with the weights of `.cell_weight_map()`, so that
#' `mean_if %*% psi` holds the contributions to an effect with loadings `psi` on
#' the selected treatment coefficients. `.fit_mean_if()` reads the arguments from
#' a fitted object.
#' @inheritParams .cell_weight_map
#' @inheritParams .cohort_mean_if
#' @param beta_hat Numeric; coefficients in the original coordinates.
#' @param x A validated fitted estimator object.
#' @return An `N` x (number of selected treatment coefficients) matrix.
#' @keywords internal
#' @noRd
.treat_coef_mean_if <- function(
	X_ints,
	X_final,
	beta_hat,
	treat_inds,
	treat_int_inds,
	sel_feat_inds,
	sig_eps_sq,
	sig_eps_c_sq,
	N,
	T,
	G
) {
	if (length(treat_int_inds) == 0L) {
		n_coefs <- if (is.null(sel_feat_inds) || anyNA(sel_feat_inds)) {
			length(treat_inds)
		} else {
			sum(sel_feat_inds %in% treat_inds)
		}
		return(matrix(0, N, n_coefs))
	}
	.cohort_mean_if(
		X_ints = X_ints,
		beta_int = beta_hat[treat_int_inds],
		treat_int_inds = treat_int_inds,
		omega = .cell_weight_map(
			X_ints = X_ints,
			X_final = X_final,
			treat_inds = treat_inds,
			sel_feat_inds = sel_feat_inds,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			N = N,
			T = T
		),
		N = N,
		T = T,
		G = G
	)
}

.fit_mean_if <- function(x, sel_feat_inds) {
	.treat_coef_mean_if(
		X_ints = x$internal$X_ints,
		X_final = x$internal$X_final,
		beta_hat = x$beta_hat,
		treat_inds = x$treat_inds,
		treat_int_inds = x$treat_int_inds,
		sel_feat_inds = sel_feat_inds,
		sig_eps_sq = x$sig_eps_sq,
		sig_eps_c_sq = x$sig_eps_c_sq,
		N = x$N,
		T = x$T,
		G = x$G
	)
}

#' Variance of one effect from the estimated cohort covariate means
#' @param mean_if Matrix from `.cohort_mean_if()` (selected treatment
#'   coefficients in columns), or `NULL` for none.
#' @param psi Numeric; loadings of the effect on those coefficients.
#' @return Numeric scalar on the squared-standard-error scale.
#' @keywords internal
#' @noRd
.cohort_mean_var <- function(mean_if, psi) {
	if (is.null(mean_if)) {
		return(0)
	}
	sum((mean_if %*% psi)^2)
}
