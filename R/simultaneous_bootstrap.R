# Multiplier-bootstrap simultaneous bands for simultaneousCIs().
#
# Perturbs the per-unit influence-function (IF) matrix `F` (N_units x K) with
# random multipliers and reads the sup-t critical value off the bootstrap
# distribution (Chernozhukov-Chetverikov-Kato 2013). Scales to large families,
# is heteroskedasticity/cluster-robust by construction, and extends to the
# high-dimensional (`p >= NT`) regime (debiased center on an internal q = 1
# fused-lasso nuisance). A second, independent multiplier stream covers the
# per-unit propensity IF `F_pi` (`event_study`) and the contributions of the
# estimated cohort covariate means (fits with covariates).

#' Draw multiplier-bootstrap weights
#'
#' @description `N x B` matrix of mean-zero, unit-variance multipliers, one column
#'   per bootstrap replicate. `"rademacher"` draws `+/-1` with probability 1/2;
#'   `"mammen"` draws the two-point distribution of Mammen (1993) (mean 0,
#'   variance 1, third moment 1); `"webb"` draws the six-point distribution of
#'   Webb (2013), values `+/- sqrt(1.5)`, `+/- 1`, `+/- sqrt(0.5)` each with
#'   probability 1/6 (mean 0, variance 1) -- preferred with very few clusters,
#'   where the `2^N` Rademacher sign vectors are too coarse.
#' @keywords internal
#' @noRd
.draw_multipliers <- function(N, B, type = c("rademacher", "mammen", "webb")) {
	type <- match.arg(type)
	if (type == "rademacher") {
		matrix(
			sample(c(-1, 1), size = N * B, replace = TRUE),
			nrow = N,
			ncol = B
		)
	} else if (type == "webb") {
		# Webb (2013) six-point distribution: mean 0, E[w^2] = 1.
		webb_vals <- c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5))
		matrix(
			sample(webb_vals, size = N * B, replace = TRUE),
			nrow = N,
			ncol = B
		)
	} else {
		# Mammen two-point: values a1 < 0 < a2 with P(a1) = p1.
		phi <- (1 + sqrt(5)) / 2
		a1 <- 1 - phi # = -(sqrt(5)-1)/2
		a2 <- phi # = (sqrt(5)+1)/2
		p1 <- (sqrt(5) + 1) / (2 * sqrt(5))
		draws <- ifelse(
			matrix(stats::runif(N * B), nrow = N, ncol = B) < p1,
			a1,
			a2
		)
		matrix(draws, nrow = N, ncol = B)
	}
}

#' @title Validate shared multiplier-bootstrap `B` / `seed` arguments
#' @description Shared validation for the bootstrap replicate count `B` (a single
#'   positive integer) and `seed` (`NULL` or a single integer) used by both
#'   `simultaneousCIs(method = "bootstrap")` and
#'   `debiasedATT(method = "bootstrap")`, so the two cannot silently drift
#'   on what they accept. `seed` must be integer-valued (a non-integer would be
#'   silently truncated by `set.seed()`), and **both** arguments are
#'   range-checked against `+/- .Machine$integer.max` via
#'   `.exceeds_integer_max()`, so neither can reach `as.integer()` and become
#'   `NA` (#440). When **both** arguments are invalid the `B` error is reported
#'   first.
#' @param B,seed The arguments to validate.
#' @param fn_name Character; the caller's name, for the error message prefix.
#' @return `B` coerced to integer.
#' @keywords internal
#' @noRd
.validate_boot_args <- function(B, seed, fn_name) {
	B <- .assert_scalar_int(B, "B", lo = 1, fn_name = fn_name)
	.assert_scalar_int(seed, "seed", allow_null = TRUE, fn_name = fn_name)
	B
}

#' Per-unit regression influence-function matrix `F_reg` (N_units x K), fixed-p
#'
#' @description
#' For each effect `k`, the per-unit regression IF is
#' `F_reg[i, k] = sum_t (x_{it}' v_k) * resid_{it}`, vectorized as
#' `F_reg = XEps %*% V` with `XEps = rowsum(X_sel_c * resid, unit)` and
#' `v_k = solve(Sig, Psi_full[,k] / scales)`, `Sig = X_sel_c'X_sel_c / n`. The
#' columns of `X_sel_c` are centered and divided by `scales`, which cancel in
#' `F_reg`. `resid` are the OLS-refit residuals on that design, so by construction
#' `crossprod(F_reg)/(NT)^2` equals the cluster-robust `Sigma_1` up to the
#' finite-sample factor `N/(N-1)`. This is `debiasedATT()`'s `(X v) * resid` score
#' generalized to `K` columns. Fixed-`p` (`p_sel < NT`) only; see
#' `.build_regression_if_highdim()` for the `p >= NT` regime.
#'
#' @param X_sel Numeric `NT x p_sel`; the SELECTED-support design (uncentered).
#' @param y Numeric; the (post-GLS) response, length `>= NT`.
#' @param N,T Integers; units and periods.
#' @param Psi_full Numeric `p_sel x K`; effect contrasts mapped to the selected
#'   support and zero-padded over nuisance columns.
#' @return `F_reg`, an `N x K` matrix, with attribute `highdim = FALSE`.
#' @keywords internal
#' @noRd
.build_regression_if <- function(X_sel, y, N, T, Psi_full) {
	n <- N * T
	X_sel_c <- my_scale(X_sel)
	# Indexed by row, so that solve() reports a row-count mismatch.
	Psi_scaled <- Psi_full / attr(X_sel_c, "scaled:scale")[row(Psi_full)]
	# OLS-refit residuals on the selected support (matches
	# .compute_cluster_robust_sandwich; the intercept is absorbed by centering).
	ols_fit <- stats::lm.fit(cbind(1, X_sel_c), y[seq_len(n)])
	resid <- ols_fit$residuals
	unit <- rep(seq_len(N), each = T)
	XEps <- rowsum(X_sel_c * resid, group = unit, reorder = FALSE) # N x p_sel
	Sig <- crossprod(X_sel_c) / n
	K <- ncol(Psi_full)
	V <- matrix(0, ncol(X_sel_c), K)
	# Route a singular centered Gram through an actionable message rather than
	# solve()'s bare LAPACK "system is computationally singular" error, matching
	# the analytic path's getGramInv() "not invertible" handling (#403).
	tryCatch(
		{
			for (k in seq_len(K)) {
				V[, k] <- solve(Sig, Psi_scaled[, k])
			}
			# Rounding can make a singular Gram invertible, so solve() alone can
			# miss a redundant column.
			if (ols_fit$rank <= ncol(X_sel_c)) {
				stop("lm.fit() drops a redundant column")
			}
		},
		error = function(e) {
			# Carry the original message: this handler catches every error from
			# the loop (e.g. a `Psi_full` row-count mismatch), not only rank
			# deficiency.
			stop(
				"simultaneousCIs(method = \"bootstrap\"): the centered Gram ",
				"matrix on the selected support is not invertible, so the ",
				"regression influence function cannot be formed (the selected ",
				"support is rank-deficient, e.g. collinear selected columns). ",
				"Original error: ",
				conditionMessage(e),
				call. = FALSE
			)
		}
	)
	F_mat <- XEps %*% V
	attr(F_mat, "highdim") <- FALSE
	F_mat
}

#' Per-unit regression IF, high-dimensional (p >= NT) regime
#'
#' @description
#' The full-design desparsified construction of `debiasedATT()` (#31), generalized
#' to `K` effects. With `p >= NT` the OLS refit overfits and the Gram `X'X/n` is
#' singular, so this uses the *full* (uncentered) design `X`, the residuals
#' `resid` its caller supplies, and a per-effect **nodewise (desparsified-lasso)**
#' direction `v_k = riesz_lasso(Sig, targets[,k], lambda_node_k)`. Then
#' `F[i,k] = sum_t (x_{it}' v_k) * resid_{it}` -- exactly `debiasedATT()`'s
#' high-dim per-unit score, one direction per effect. `targets[,k]` is effect
#' `k`'s direction in the full theta-space (`A' a_beta_k`). NOT post-selection:
#' uniformly valid under the desparsified-lasso conditions of the
#' high-dimensional FETWFE theory (Theorem `debiased.highdim.joint.thm`). `lambda_node = lambda_c * max(|target|)
#' * sqrt(log p / N)`.
#'
#' @param X Numeric `NT x p`; the FULL (uncentered) design.
#' @param resid Numeric length `NT`; the nuisance residuals
#'   `y - theta[1] - X theta[-1]` (the high-dim center uses the q=1 fused-lasso
#'   nuisance, #303). This helper is residual-agnostic.
#' @param N,T Integers.
#' @param targets Numeric `p x K`; per-effect full theta-space directions.
#' @param lambda_c,riesz_max_iter,riesz_tol Nodewise-solver controls.
#' @param Sig Optional precomputed Gram `crossprod(X) / n`; the high-dim
#'   `event_study` caller hoists it so the regression and propensity channels
#'   share one `O(NT p^2)` crossprod. `NULL` (the default) computes it here.
#' @return `F`, `N x K`, with attributes `highdim = TRUE` and `diagnostics`
#'   (per-effect feasibility / converged / lambda_node).
#' @keywords internal
#' @noRd
.build_regression_if_highdim <- function(
	X,
	resid,
	N,
	T,
	targets,
	lambda_c = 1.0,
	riesz_max_iter = 5000L,
	riesz_tol = 1e-9,
	Sig = NULL
) {
	n <- N * T
	p <- ncol(X)
	if (is.null(Sig)) {
		Sig <- crossprod(X) / n # full, uncentered (debiasedATT convention)
	}
	unit <- rep(seq_len(N), each = T)
	K <- ncol(targets)
	F_mat <- matrix(0, N, K)
	feasibility <- numeric(K)
	converged <- logical(K)
	lambda_node <- numeric(K)
	for (k in seq_len(K)) {
		nodewise <- .solve_nodewise(
			Sig,
			targets[, k],
			p = p,
			N = N,
			lambda_c = lambda_c,
			max_iter = riesz_max_iter,
			tol = riesz_tol
		)
		v_k <- nodewise$v
		lambda_node[k] <- nodewise$lambda_node
		feasibility[k] <- nodewise$feasibility
		converged[k] <- nodewise$converged
		score_k <- as.numeric((X %*% v_k) * resid)
		F_mat[, k] <- rowsum(score_k, group = unit, reorder = FALSE)
	}
	attr(F_mat, "highdim") <- TRUE
	attr(F_mat, "diagnostics") <- list(
		feasibility = feasibility,
		converged = converged,
		lambda_node = lambda_node
	)
	F_mat
}

#' Debiased per-cohort-time effects for the high-dim propensity channel (#309)
#'
#' @description
#' Desparsifies each treatment cell's effect `tau_{g,t}` for the high-dimensional
#' (`p >= NT`) `event_study` propensity channel. The post-selection bridge zeroes
#' some cells, so feeding `theta_sel` into `.build_propensity_if()` lets a zeroed
#' cohort contribute `0` to `Sigma_2` while the (debiased) band CENTER counts its
#' non-zero value -- a center/variance inconsistency that undercovers in the
#' heterogeneous-cohort regime. This returns the DEBIASED per-cell values so the
#' propensity channel matches the debiased center.
#'
#' Each cell value mirrors `debiasedATT()`: `tau_db[j] = cell_targets[,j]' theta_q1`
#' `+ mean_n((X v_j) * resid)`, with `v_j = riesz_lasso(Sig, cell_targets[,j],`
#' `lambda_node_j)` -- the same q=1 nuisance / residuals / nodewise machinery the
#' regression channel uses (`.build_regression_if_highdim()`). Because the band
#' center desparsifies the pooled event-time direction (`targets[,k]`) while the
#' propensity channel pools per-cell debiased values, and `riesz_lasso` is
#' nonlinear in its target, the two agree only at leading order (a second-order
#' variance residual). This removes the first-order post-selection inconsistency
#' (a bridge-zeroed cohort contributing 0 vs its O(1) debiased magnitude); the
#' residual is the deliberate scope boundary of #309. Forcing the band center to
#' equal the pooled per-cell average merely shifts the identical gap onto
#' `Sigma_1` (remaining second-order in the variance), so the residual is
#' deliberately left rather than "fixed." Deterministic (no RNG).
#'
#' @param X Numeric `NT x p`; the FULL (uncentered) design.
#' @param resid Numeric length `NT`; the q=1 nuisance residuals (shared with
#'   `.build_regression_if_highdim()`).
#' @param N,T Integers.
#' @param theta_q1_slopes Numeric length `p`; the q=1 nuisance slopes
#'   (`theta_q1[-1]`), shared with the regression-channel center.
#' @param cell_targets Numeric `p x num_treats`; per-cell full theta-space
#'   directions (`A' e_{treat_inds[j]}`).
#' @param lambda_c,riesz_max_iter,riesz_tol Nodewise-solver controls (as for
#'   `.build_regression_if_highdim()`).
#' @param Sig Optional precomputed Gram `crossprod(X) / n`, shared with
#'   `.build_regression_if_highdim()` so the two channels do one crossprod, not
#'   two. `NULL` (the default) computes it here.
#' @return A list with `tau_db` (length `num_treats`) and `diagnostics`
#'   (per-cell `feasibility` / `converged` / `lambda_node`).
#' @keywords internal
#' @noRd
.build_debiased_treat_cells_highdim <- function(
	X,
	resid,
	N,
	T,
	theta_q1_slopes,
	cell_targets,
	lambda_c = 1.0,
	riesz_max_iter = 5000L,
	riesz_tol = 1e-9,
	Sig = NULL
) {
	n <- N * T
	p <- ncol(X)
	if (is.null(Sig)) {
		Sig <- crossprod(X) / n
	}
	num_treats <- ncol(cell_targets)
	tau_db <- numeric(num_treats)
	feasibility <- numeric(num_treats)
	converged <- logical(num_treats)
	lambda_node <- numeric(num_treats)
	for (j in seq_len(num_treats)) {
		a_j <- cell_targets[, j]
		nodewise <- .solve_nodewise(
			Sig,
			a_j,
			p = p,
			N = N,
			lambda_c = lambda_c,
			max_iter = riesz_max_iter,
			tol = riesz_tol
		)
		v_j <- nodewise$v
		lambda_node[j] <- nodewise$lambda_node
		feasibility[j] <- nodewise$feasibility
		converged[j] <- nodewise$converged
		# q=1 plug-in + desparsified correction mean_n((X v_j) * resid). The mean
		# is over all n = N*T rows (matching debiasedATT()'s mean(score) and
		# colSums(F_reg)/(N*T)), NOT over units.
		corr_j <- sum((X %*% v_j) * resid) / n
		tau_db[j] <- as.numeric(crossprod(a_j, theta_q1_slopes)) + corr_j
	}
	list(
		tau_db = tau_db,
		diagnostics = list(
			feasibility = feasibility,
			converged = converged,
			lambda_node = lambda_node
		)
	)
}

#' Per-unit cohort-probability (propensity) influence-function matrix `F_pi`
#'
#' @description
#' The `event_study` family is the one family whose simultaneous-band variance
#' carries a non-zero cohort-probability (propensity) channel `Sigma_2`: each
#' event-time effect pools across the cohorts treated by that event time, with
#' weights equal to the estimated cohort-membership probabilities, so
#' estimating those probabilities contributes variance.
#' This builds the per-unit influence function of that channel, the delta-method
#' image of the IF `xi_i = e_{W_i} - psi*` (paper `\eqref{psi.if.assum}`;
#' `e_{W_i}` is the one-hot of row `i`'s cohort, `0` for never-treated):
#'
#'   `F_pi[i, k] = T * a_k' (e_{W_i} - pi_hat)`,  `a_k = J_k theta_sel`  (length `G`).
#'
#' Per-effect this reproduces the analytic `V_2 = v_psi = M' grad-f' Sigma_M
#' grad-f M`, so `colSums(F_pi^2) / (N*T)^2 == diag(Sigma_2)` exactly
#' (because `sum_i (e_{W_i} - pi_hat)(e_{W_i} - pi_hat)' = N * Sigma_pi`). The
#' leading `c = T` is PINNED by matching that anchor against
#' `.assemble_joint_cov_var2`'s `diag(Sigma_2)_k = T * a_k' Sigma_pi a_k / (N*T)
#' = a_k' Sigma_pi a_k / N` -- no factor-of-N/T/NT freedom.
#'
#' This channel is perturbed with its OWN independent multiplier stream (`eta`),
#' separate from the regression channel's (`xi`): the summands `f_reg,i` and
#' `f_pi,i` of the paper's per-unit IF have ZERO cross-term (proof of Thm C.1, "Step 5 -- verify the cross-covariance vanishes":
#' `E[IF^{(beta)}_{(it)} xi_i'] = 0` since `w_{it}` and `xi_i` are both
#' `(W_i, X_i)`-measurable while the GLS residual is conditionally mean-zero).
#' A SHARED multiplier would inject the empirical `sum_i F_reg[i,k] F_pi[i,k]`
#' cross-term (absent from the analytic `Sigma`), mis-studentizing the sup-t.
#'
#' Per-unit ordering is irrelevant (the two channels use independent multipliers,
#' so there is no cross-channel pairing to preserve), so `F_pi` is assembled from
#' cohort COUNTS alone: with `A = [a_1 ... a_K]` (`G x K`) and the constant row
#' `c0 = pi_hat' A` (length `K`), stack `n_g = round(N * pi_hat_g)` copies of the
#' centered one-hot `T * (A[g, ] - c0)` for `g = 1..G`, then `n_never = N - sum
#' n_g` copies of `-T * c0` (the never-treated row, `e = 0`). `Sigma_2 != 0` only
#' for `event_study`; the other families have zero Jacobians, hence `F_pi == 0`.
#'
#' @param J_list Length-`K` list of per-effect cohort-weight Jacobians from
#'   `.build_j_list_for_family(family = "event_study", ...)`; each is `G x p_sel`.
#'   Used only to build `A` on the fixed-p path; `NULL` when `A` is supplied.
#' @param theta_sel Numeric length `p_sel`; the selected-support treatment-effect
#'   parameters (theta-space for FETWFE, beta-space for the OLS family / BETWFE).
#'   Used only on the fixed-p path; `NULL` when `A` is supplied.
#' @param cohort_probs_overall Numeric; cohort-membership probabilities
#'   (length `>= G`; `[1:G]` are the treated cohorts, the residual mass is
#'   never-treated).
#' @param G Integer; number of treated cohorts.
#' @param N,T Integers; units and periods. (Period arg named `T` to match the
#'   sibling variance helpers `.assemble_joint_cov_var2()` / `.build_jacobian()`.)
#' @param A Optional `G x K` matrix `[a_1 ... a_K]` precomputed by the caller. When
#'   supplied (the high-dim `event_study` path, #309) it is the debiased cohort
#'   effect matrix and `J_list` / `theta_sel` are ignored; when `NULL` (fixed-p)
#'   it is built from `J_list %*% theta_sel`.
#' @param caller Character scalar; the user-facing entry point on whose behalf
#'   this helper runs, prefixed to the cohort-count guard's error message so the
#'   user sees the function they actually called. The helper is shared by
#'   `simultaneousCIs(method = "bootstrap")` (the default) and
#'   `debiasedATT(method = "bootstrap")`; it affects the error text only.
#' @return `F_pi`, an `N x K` numeric matrix (`K = ncol(A)`).
#' @keywords internal
#' @noRd
.build_propensity_if <- function(
	J_list = NULL,
	theta_sel = NULL,
	cohort_probs_overall,
	G,
	N,
	T,
	A = NULL,
	caller = "simultaneousCIs()"
) {
	pi_hat <- cohort_probs_overall[seq_len(G)]
	# Force G x K so G == 1 does not collapse vapply() to a length-K vector.
	if (is.null(A)) {
		K <- length(J_list)
		A <- matrix(
			vapply(
				seq_len(K),
				function(k) as.numeric(J_list[[k]] %*% theta_sel),
				numeric(G)
			),
			nrow = G,
			ncol = K
		)
	}
	K <- ncol(A)
	c0 <- as.numeric(crossprod(pi_hat, A))
	n_g <- round(N * pi_hat)
	n_never <- N - sum(n_g)
	# Verify `N * pi_hat` is near-integral so corrupted `cohort_probs_overall`
	# cannot silently absorb rounding residuals into the never-treated row (#403).
	# Ceiling 0.25 keeps the guard active at large N (since `abs(N * pi_hat - n_g)`
	# <= 0.5 by construction); `8 * N * eps` covers `N * (n_g / N) - n_g`
	# round-trip rounding; `sqrt(eps)` floors small N.
	tol <- min(
		0.25,
		max(sqrt(.Machine$double.eps), 8 * N * .Machine$double.eps)
	)
	if (n_never < 0L || any(abs(N * pi_hat - n_g) > tol)) {
		stop(
			caller,
			": could not recover integer cohort counts from ",
			"`cohort_probs_overall` for the propensity influence function.",
			call. = FALSE
		)
	}
	blocks <- vector("list", G + 1L)
	for (g in seq_len(G)) {
		blocks[[g]] <- matrix(
			rep(T * (A[g, ] - c0), each = n_g[g]),
			nrow = n_g[g],
			ncol = K
		)
	}
	blocks[[G + 1L]] <- matrix(
		rep(-T * c0, each = n_never),
		nrow = n_never,
		ncol = K
	)
	do.call(rbind, blocks)
}

#' Studentized sup-t multiplier-bootstrap critical value
#'
#' @description
#' Given the per-unit regression IF matrix `F` (`N x K`) and, optionally, a
#' matrix `F_pi` with the per-unit rows of the channels that depend on the
#' cohorts and covariates only (`.build_propensity_if()` for `event_study`, and
#' below it `.cohort_mean_if()` for a fit with covariates; both mean-zero),
#' centers each column of `F`
#' (`F_centered = F - colMeans(F)`, Theorem `debiased.highdim.joint.thm` and
#' Theorem `thm:mb-validity` Step 2; a no-op on fixed-`p` where OLS normal
#' equations force `colMeans(F) == 0`), draws `B` multiplier-bootstrap
#' replicates of the studentized max-statistic
#' `T_b = max_k |sum_i xi_i F_centered[i,k] + sum_i eta_i F_pi[i,k]| / sd_k`,
#' `sd_k = sqrt(css_reg_centered_k + css_pi_k)`, and returns the `(1 - alpha)`
#' quantile as the simultaneous critical value, along with the per-effect
#' standard errors (using uncentered `css_reg = colSums(F^2)` per Eq.
#' `debiased.att.se`). The multiplier streams `xi` (regression) and `eta` (one
#' multiplier per row of `F_pi`) are INDEPENDENT, reproducing the paper's
#' `Var(f_i) = V_1 + V_2 + V_3` without cross-terms (Thm C.1). Effects
#' `.band_nondegenerate()` classes degenerate are excluded from the max.
#'
#' When `F_pi_mat` is `NULL` (a fit without covariates, families other than
#' `event_study`), the `eta` stream is not drawn.
#'
#' @param var_ref Numeric scalar; the degeneracy reference variance, in variance
#'   units, which the function scales by `n^2`.
#' @param w2 Passed to `.band_nondegenerate()`; see its `w2`.
#' @return A list with `crit` (scalar), `ses` (length-K), `nondeg`
#'   (logical length-K), and `boot_max` (length-B, or `NULL` in the degenerate
#'   single-effect branch).
#' @keywords internal
#' @noRd
.simultaneous_bootstrap_crit <- function(
	F_mat,
	F_pi_mat = NULL,
	n,
	alpha,
	B,
	var_ref,
	w2,
	multiplier = c("rademacher", "mammen", "webb"),
	seed = NULL
) {
	multiplier <- match.arg(multiplier)
	N <- nrow(F_mat)
	K <- ncol(F_mat)
	n_obs_sq <- n^2 # (N*T)^2
	F_centered <- F_mat - rep(colMeans(F_mat), each = N)
	css_reg_centered <- colSums(F_centered^2)
	css_reg <- colSums(F_mat^2) # uncentered regression sum of squares (Eq. debiased.att.se)
	css_pi <- if (is.null(F_pi_mat)) {
		rep(0, K) # regression channel only
	} else {
		colSums(F_pi_mat^2)
	}
	# Combined centered sd_k^2 (equals diag(Sigma_1 + Sigma_2 + Sigma_3) on
	# fixed-p).
	col_ss_centered <- css_reg_centered + css_pi
	# Degeneracy uses the COMBINED centered column sums, so a propensity-only-
	# variance effect is not dropped and `sd_k[nondeg] > 0` holds.
	# `col_ss_centered` sits on `n^2` times the variance scale, so
	# `.band_nondegenerate()` gets the reference on that scale too.
	nondeg <- .band_nondegenerate(col_ss_centered, n_obs_sq * var_ref, w2)
	sd_k <- sqrt(col_ss_centered)
	# Apply cadjust = N/(N-1) to the uncentered regression channel only
	# (matching analytic cluster Sigma_1, while Sigma_2 and Sigma_3 carry no
	# cadjust), so the event_study bootstrap SE matches the analytic cluster SE
	# to machine precision. cadjust is deliberately NOT applied to the
	# studentization (`col_ss_centered` above): `crit` calibrates on the
	# centered correlation matrix (matching cov2cor(Sigma_1 + Sigma_2 + Sigma_3)
	# on fixed-p), giving an O(1/N) weighting shift vs analytic
	# qmvnorm for event_study (#302). Reused on the high-dim channel for
	# uniformity (marginally wider than debiasedATT()'s regression SE).
	cadjust <- N / (N - 1)
	ses <- sqrt((cadjust * css_reg + css_pi) / n_obs_sq)

	draw_boot <- function() {
		Xi <- .draw_multipliers(N, B, multiplier) # N x B
		G <- crossprod(F_centered[, nondeg, drop = FALSE], Xi) # K_nd x B
		if (!is.null(F_pi_mat)) {
			Eta <- .draw_multipliers(nrow(F_pi_mat), B, multiplier) # independent of Xi
			G <- G + crossprod(F_pi_mat[, nondeg, drop = FALSE], Eta)
		}
		apply(abs(G) / sd_k[nondeg], 2, max) # length-B sup-t sample T_b
	}
	# With 0 or 1 non-degenerate effect, sup-t reduces to pointwise |Z|/sd
	# (exact quantile qnorm(1 - alpha/2)); skip the draw (also avoids empty max()
	# when all effects are degenerate). `boot_max = NULL` signals this branch.
	if (sum(nondeg) <= 1L) {
		crit <- stats::qnorm(1 - alpha / 2)
		boot_max <- NULL
	} else {
		# Non-NULL seed: reproducible draw with RNG restored; NULL: draw from
		# ambient RNG (do not wrap -- restoring RNG would repeat identical draws).
		boot_max <- if (is.null(seed)) {
			draw_boot()
		} else {
			.with_preserved_rng(seed, draw_boot())
		}
		crit <- stats::quantile(
			boot_max,
			probs = 1 - alpha,
			names = FALSE,
			type = 7
		)
		# Floor MC sup-t quantile at qnorm(1 - alpha/2) (#393): under strong
		# cross-effect correlation, the B-draw estimate can dip below the
		# pointwise quantile and put the simultaneous band inside the pointwise one.
		crit <- max(crit, stats::qnorm(1 - alpha / 2))
	}

	list(crit = crit, ses = ses, nondeg = nondeg, boot_max = boot_max)
}

#' Prepare and run the bootstrap path for `simultaneousCIs()`
#'
#' @description
#' Called by `.simultaneous_cis_impl()` when `method = "bootstrap"`. Builds the
#' full-design directions of the high-dimensional `fetwfe` regime
#' (`highdim_spec`) and the `event_study` family's per-effect cohort-weight
#' Jacobians (`family_spec$J_list`), then returns
#' `.simultaneous_cis_bootstrap()`. It calls no precondition: the bootstrap route
#' enters through `simultaneousCIs()`'s methods, which validate the object first.
#' @inheritParams .simultaneous_cis_bootstrap
#' @param x The fitted object.
#' @param highdim_fetwfe_bootstrap Logical scalar from `.simultaneous_cis_impl()`,
#'   `TRUE` for a `p >= NT` `fetwfe` fit.
#' @param family_spec As for `.simultaneous_cis_bootstrap()`; this helper sets
#'   `J_list`, replacing any it receives.
#' @param psi_tes_mat Numeric `K x num_treats`; row `k` is the contrast that
#'   picks effect `k` out of the treatment-effect vector.
#' @param first_inds,cohort_offsets_int The cohort-block starts and cohort
#'   offsets.
#' @param d_inv_treat_sel The treatment-block map on the selected columns, from
#'   `.resolve_selected_support()`; `NULL` when the selected support is empty.
#' @return An object of S3 class `"simultaneous_cis"`.
#' @keywords internal
#' @noRd
.simultaneous_cis_bootstrap_dispatch <- function(
	x,
	highdim_fetwfe_bootstrap,
	boot_opts,
	fit_ctx,
	family_spec,
	psi_tes_mat,
	first_inds,
	cohort_offsets_int,
	d_inv_treat_sel
) {
	family <- family_spec$family
	K <- family_spec$K
	T_ <- fit_ctx$T
	G <- fit_ctx$G
	treat_inds <- fit_ctx$treat_inds
	num_treats <- length(treat_inds)
	sel_treat_inds_shifted <- fit_ctx$sel_treat_inds_shifted
	cohort_probs_overall <- fit_ctx$cohort_probs_overall
	# Full theta-space directions `targets = A' a_beta` for high-dim FETWFE only
	# (non-fetwfe `p >= NT` fits and fixed-p fits leave `targets = NULL` and use
	# the selected-support construction).
	targets <- NULL
	cell_targets <- NULL
	a_att <- NULL
	A_int <- NULL
	cell_contrasts <- NULL
	if (highdim_fetwfe_bootstrap) {
		p <- x$p
		A <- genFullInvFusionTransformMat(
			first_inds = first_inds,
			T = T_,
			G = G,
			d = x$d,
			num_treats = num_treats,
			fusion_structure = x$fusion_structure,
			d_inv_treat = x$internal$d_inv_treat
		)
		a_beta_mat <- matrix(0, p, K)
		a_beta_mat[treat_inds, ] <- t(psi_tes_mat)
		targets <- crossprod(A, a_beta_mat)
		A_int <- A[x$treat_int_inds, , drop = FALSE]
		cell_contrasts <- t(psi_tes_mat)
		# Per-cell directions `A' e_{treat_inds[j]}` for high-dim event_study Sigma_2.
		if (identical(family, "event_study")) {
			E_cells <- matrix(0, p, num_treats)
			E_cells[cbind(treat_inds, seq_len(num_treats))] <- 1
			cell_targets <- crossprod(A, E_cells)
		}
		# Overall-ATT direction for `lambda_c = "cv"`; see
		# `.build_att_theta_direction()`.
		a_att <- .build_att_theta_direction(
			x,
			first_inds = first_inds,
			p = p,
			A = A
		)
	}
	# Skip `J_list` on empty selected support (`d_inv_treat_sel = NULL` would
	# crash `.build_j_list_for_family()` on `ncol(NULL)`); the high-dim
	# propensity channel uses `j_cells` / `A_db` instead.
	J_list <- if (
		identical(family, "event_study") &&
			length(sel_treat_inds_shifted) > 0L
	) {
		.build_j_list_for_family(
			family = family,
			K = K,
			G = G,
			T = T_,
			cohort_offsets_int = cohort_offsets_int,
			first_inds = first_inds,
			cohort_probs_overall = cohort_probs_overall,
			d_inv_treat_sel = d_inv_treat_sel
		)
	} else {
		NULL
	}
	# Identity-map cohort-weight Jacobians for re-pooling debiased per-cell
	# effects (`A_db[, k] = j_cells[[k]] %*% tau_db`) in high-dim event_study.
	j_cells <- if (identical(family, "event_study") && !is.null(cell_targets)) {
		.build_j_list_for_family(
			family = family,
			K = K,
			G = G,
			T = T_,
			cohort_offsets_int = cohort_offsets_int,
			first_inds = first_inds,
			cohort_probs_overall = cohort_probs_overall,
			d_inv_treat_sel = diag(num_treats)
		)
	} else {
		NULL
	}
	family_spec["J_list"] <- list(J_list)
	.simultaneous_cis_bootstrap(
		boot_opts = boot_opts,
		fit_ctx = fit_ctx,
		family_spec = family_spec,
		highdim_spec = list(
			targets = targets,
			a_att = a_att,
			cell_targets = cell_targets,
			j_cells = j_cells,
			A_int = A_int,
			cell_contrasts = cell_contrasts
		)
	)
}

#' Bootstrap path for `simultaneousCIs()`
#'
#' @description
#' Called by `.simultaneous_cis_bootstrap_dispatch()`. Builds the per-unit IF
#' matrix from the already-resolved selected support + effect contrasts, runs
#' the multiplier bootstrap, and returns the same `"simultaneous_cis"` S3 object
#' the analytic path returns, plus `method` / `B` / `seed` / `multiplier`
#' fields. The regression IF `F_reg` has one multiplier stream. A second,
#' independent stream covers the two channels that depend on the cohorts and
#' covariates only (`Sigma = Sigma_1 + Sigma_2 + Sigma_3`): the estimated cohort
#' covariate means, for every family of a fit with covariates, and the per-unit
#' propensity IF of the `event_study` family (`.build_propensity_if()`), from
#' `family_spec$J_list`, `fit_ctx$theta_sel`, `fit_ctx$cohort_probs_overall` and
#' `fit_ctx$G`. The other families have zero cohort-probability variance. Both
#' channels apply in either regime. Each regime's regression IF, band center and
#' cohort-mean contributions come from its own helper,
#' `.simultaneous_bootstrap_regression_highdim()` or
#' `.simultaneous_bootstrap_regression_fixedp()`.
#' @param boot_opts Named list of the bootstrap controls: `alpha` (numeric
#'   scalar), `B` (integer, from `.validate_boot_args()`), `seed` (`NULL` or a
#'   single integer), `multiplier` (`"rademacher"`, `"mammen"` or `"webb"`),
#'   `lambda_c` (a positive number or `"cv"`), `riesz_max_iter` (integer, from
#'   `.validate_highdim_nodewise_args()`), `riesz_tol` (a positive number) and
#'   `cv_time_budget` (a positive number of seconds, or `Inf`).
#' @param fit_ctx Named list of fit quantities, from `.simultaneous_cis_impl()`'s
#'   slot reads and selected support: `X_final` (the `N*T x p` design),
#'   `y_final` (the response, with at least `N*T` entries: on `add_ridge = TRUE`
#'   fits it is the ridge-augmented `N*T + p` vector, and each regime reads only
#'   its first `N*T`, the high-dimensional channel by slicing it and the fixed-p
#'   channel through `.build_regression_if()`, which slices it), `N`, `T` and `G`
#'   (integers: units, periods and treated cohorts), `treat_inds` (the
#'   treatment-effect columns of `X_final`), `sel_feat_inds`,
#'   `sel_treat_inds_shifted` and `theta_sel` (from
#'   `.resolve_selected_support()`), `cohort_probs_overall` (numeric; see
#'   `.build_propensity_if()`), `var_ref` (numeric scalar; see
#'   `.simultaneous_bootstrap_crit()`'s `var_ref`), `X_ints`, `treat_int_inds`,
#'   `beta_hat`, `sig_eps_sq`, and `sig_eps_c_sq` (see `.treat_coef_mean_if()`).
#' @param family_spec Named list describing the effect family, from
#'   `.simultaneous_cis_impl()` except `J_list`, which
#'   `.simultaneous_cis_bootstrap_dispatch()` adds: `family` (character), `K`
#'   (integer, the number of effects), `Psi` (the effect contrasts on the
#'   selected treatment cells), `estimates` (numeric,
#'   length `K`; the family's point estimates), `effect_labels` (character,
#'   length `K`), `pointwise_crit` and `bonferroni_crit` (numeric scalars), `w2`
#'   (see `.simultaneous_bootstrap_crit()`'s `w2`), and `J_list` (the per-effect
#'   cohort-weight Jacobians from `.build_j_list_for_family()`; `NULL` unless
#'   `family` is `"event_study"` with a non-empty selected support).
#' @param highdim_spec Named list of the full-design directions of the
#'   high-dimensional `fetwfe` regime, from
#'   `.simultaneous_cis_bootstrap_dispatch()`: `targets` (`p x K`), `a_att`
#'   (length `p`; the overall-ATT direction that `lambda_c = "cv"` selects on),
#'   `cell_targets` (`p x num_treats`), `j_cells` (the per-effect cohort-weight
#'   Jacobians on the identity cell map), `A_int` (the rows of the fusion map that
#'   turn `theta` into the treatment-covariate interactions) and `cell_contrasts`
#'   (`num_treats x K`). Every field is `NULL` outside that regime, and
#'   `cell_targets` and `j_cells` are `NULL` unless `family` is `"event_study"`.
#' @keywords internal
#' @noRd
.simultaneous_cis_bootstrap <- function(
	boot_opts,
	fit_ctx,
	family_spec,
	highdim_spec
) {
	reg <- if (!is.null(highdim_spec$targets)) {
		.simultaneous_bootstrap_regression_highdim(
			boot_opts = boot_opts,
			fit_ctx = fit_ctx,
			family_spec = family_spec,
			highdim_spec = highdim_spec
		)
	} else {
		.simultaneous_bootstrap_regression_fixedp(
			fit_ctx = fit_ctx,
			family_spec = family_spec
		)
	}
	F_mat <- reg$F_mat
	estimates_used <- reg$estimates_used
	A_db <- reg$A_db

	# Propensity channel `F_pi` for `event_study` only (`A = NULL` on fixed-p
	# uses post-selection `J_list %*% theta_sel`; high-dim passes debiased
	# `A_db`).
	F_pi_mat <- if (identical(family_spec$family, "event_study")) {
		.build_propensity_if(
			J_list = family_spec$J_list,
			theta_sel = fit_ctx$theta_sel,
			cohort_probs_overall = fit_ctx$cohort_probs_overall,
			G = fit_ctx$G,
			N = fit_ctx$N,
			T = fit_ctx$T,
			A = A_db
		)
	} else {
		NULL
	}
	# The channel of the estimated cohort means (Theorem `thm:mb-validity`) is
	# uncorrelated with the other two, so its rows enter as further summands.
	if (length(fit_ctx$treat_int_inds) > 0L) {
		F_pi_mat <- rbind(F_pi_mat, fit_ctx$N * fit_ctx$T * reg$mean_if)
	}

	.warn_simultaneous_bootstrap_feasibility(
		F_mat = F_mat,
		cell_diag = reg$cell_diag
	)
	bc <- .simultaneous_bootstrap_crit(
		F_mat,
		F_pi_mat = F_pi_mat,
		n = fit_ctx$N * fit_ctx$T,
		alpha = boot_opts$alpha,
		B = boot_opts$B,
		var_ref = fit_ctx$var_ref,
		w2 = family_spec$w2,
		multiplier = boot_opts$multiplier,
		seed = boot_opts$seed
	)
	crit <- bc$crit
	ses <- bc$ses
	adjusted_p_values <- .simultaneous_bootstrap_adjusted_p(
		bc = bc,
		estimates_used = estimates_used
	)

	ci <- data.frame(
		effect = family_spec$effect_labels,
		estimate = estimates_used,
		simultaneous_ci_low = estimates_used - crit * ses,
		simultaneous_ci_high = estimates_used + crit * ses,
		pointwise_ci_low = estimates_used - family_spec$pointwise_crit * ses,
		pointwise_ci_high = estimates_used + family_spec$pointwise_crit * ses,
		stringsAsFactors = FALSE
	)
	out <- .assemble_simultaneous_cis_result(
		ci = ci,
		adjusted_p_values = adjusted_p_values,
		critical_value = crit,
		pointwise_critical_value = family_spec$pointwise_crit,
		bonferroni_critical_value = family_spec$bonferroni_crit,
		family = family_spec$family,
		alpha = boot_opts$alpha,
		K = family_spec$K,
		extras = list(
			method = "bootstrap",
			B = boot_opts$B,
			seed = boot_opts$seed,
			multiplier = boot_opts$multiplier,
			regime = if (isTRUE(attr(F_mat, "highdim"))) {
				"high-dimensional"
			} else {
				"fixed-p"
			}
		)
	)
	out <- .attach_simultaneous_bootstrap_diagnostics(
		out = out,
		F_mat = F_mat,
		lambda_c = boot_opts$lambda_c,
		lambda_c_used = reg$lambda_c_used,
		lambda_cv = reg$lambda_cv,
		cell_diag = reg$cell_diag
	)
	class(out) <- "simultaneous_cis"
	out
}

#' High-dimensional regression channel and band center of the bootstrap
#'
#' @description
#' The `p >= NT` `fetwfe` regime of `.simultaneous_cis_bootstrap()`. Fits the
#' q=1 nuisance, resolves the node-penalty constant via
#' `.resolve_highdim_lambda_c()`, builds the regression IF with
#' `.build_regression_if_highdim()`, debiases the band center, and, for
#' `event_study`, builds the debiased per-cohort effect matrix `A_db` that the
#' propensity channel uses.
#' @inheritParams .simultaneous_cis_bootstrap
#' @return A list: `F_mat` (`N x K`, attribute `highdim = TRUE`),
#'   `estimates_used` (the length-`K` debiased band center), `mean_if` (`N x K`,
#'   `.cohort_mean_if()` with the q=1 interactions), `A_db` (`G x K`;
#'   `NULL` unless `family_spec$family` is `"event_study"` and
#'   `highdim_spec$cell_targets` is non-`NULL`), `cell_diag` (the per-cell
#'   nodewise diagnostics `feasibility` / `converged` / `lambda_node`; `NULL`
#'   whenever `A_db` is), `lambda_c_used` and `lambda_cv` (from
#'   `.resolve_highdim_lambda_c()`).
#' @keywords internal
#' @noRd
.simultaneous_bootstrap_regression_highdim <- function(
	boot_opts,
	fit_ctx,
	family_spec,
	highdim_spec
) {
	lambda_c <- boot_opts$lambda_c
	riesz_max_iter <- boot_opts$riesz_max_iter
	riesz_tol <- boot_opts$riesz_tol
	cv_time_budget <- boot_opts$cv_time_budget
	X_final <- fit_ctx$X_final
	y_final <- fit_ctx$y_final
	N <- fit_ctx$N
	T <- fit_ctx$T
	G <- fit_ctx$G
	family <- family_spec$family
	targets <- highdim_spec$targets
	a_att <- highdim_spec$a_att
	cell_targets <- highdim_spec$cell_targets
	j_cells <- highdim_spec$j_cells
	n <- N * T
	A_db <- NULL
	cell_diag <- NULL
	theta_q1 <- .fit_q1_nuisance(X_final, y_final[seq_len(n)], N, T)
	resid_q1 <- as.numeric(
		y_final[seq_len(n)] - theta_q1[1] - X_final %*% theta_q1[-1]
	)
	# Hoist full uncentered Gram once across CV, regression IF, and per-cell
	# propensity desparsification.
	Sig_hd <- crossprod(X_final) / n
	# Resolve `lambda_c` once on `a_att` (see `.build_att_theta_direction()`).
	# The CV feasibility gate checks `a_att` only, so per-cell propensity
	# directions are not guaranteed KKT-feasible at `lambda_c_used` and are
	# surfaced by per-cell diagnostics.
	lc <- .resolve_highdim_lambda_c(
		Sig = Sig_hd,
		a_att = a_att,
		X = X_final,
		N = N,
		T = T,
		lambda_c = lambda_c,
		riesz_max_iter = riesz_max_iter,
		riesz_tol = riesz_tol,
		cv_time_budget = cv_time_budget
	)
	lambda_c_used <- lc$lambda_c_used
	lambda_cv <- lc$lambda_cv
	F_mat <- .build_regression_if_highdim(
		X_final,
		resid_q1,
		N,
		T,
		targets,
		lambda_c = lambda_c_used,
		riesz_max_iter = riesz_max_iter,
		riesz_tol = riesz_tol,
		Sig = Sig_hd
	)
	# Debias band center (`q = 1` plug-in + `colSums(F_mat) / (N * T)`) so it
	# equals `debiasedATT()$att` for the matching overall-ATT contrast and avoids
	# post-selection bias.
	estimates_q1 <- as.numeric(crossprod(targets, theta_q1[-1]))
	estimates_used <- estimates_q1 + colSums(F_mat) / (N * T)
	if (identical(family, "event_study") && !is.null(cell_targets)) {
		cells <- .build_debiased_treat_cells_highdim(
			X_final,
			resid_q1,
			N,
			T,
			theta_q1_slopes = theta_q1[-1],
			cell_targets = cell_targets,
			lambda_c = lambda_c_used,
			riesz_max_iter = riesz_max_iter,
			riesz_tol = riesz_tol,
			Sig = Sig_hd
		)
		cell_diag <- cells$diagnostics
		# vapply collapses to a length-K vector when G == 1; force G x K.
		A_db <- matrix(
			vapply(
				seq_along(j_cells),
				function(k) as.numeric(j_cells[[k]] %*% cells$tau_db),
				numeric(G)
			),
			nrow = G,
			ncol = length(j_cells)
		)
	}
	list(
		F_mat = F_mat,
		estimates_used = estimates_used,
		mean_if = .cohort_mean_if(
			X_ints = fit_ctx$X_ints,
			beta_int = as.numeric(highdim_spec$A_int %*% theta_q1[-1]),
			treat_int_inds = fit_ctx$treat_int_inds,
			omega = highdim_spec$cell_contrasts,
			N = N,
			T = T,
			G = G
		),
		A_db = A_db,
		cell_diag = cell_diag,
		lambda_c_used = lambda_c_used,
		lambda_cv = lambda_cv
	)
}

#' Fixed-p regression channel and band center of the bootstrap
#'
#' @description
#' The fixed-p regime of `.simultaneous_cis_bootstrap()`, which every fit
#' outside the high-dimensional `fetwfe` regime takes: builds the regression IF
#' with `.build_regression_if()` on the selected support, with the effect
#' contrasts zero-padded over its other columns.
#' @inheritParams .simultaneous_cis_bootstrap
#' @return A list with the fields of
#'   `.simultaneous_bootstrap_regression_highdim()`'s return: `F_mat` (`N x K`,
#'   attribute `highdim = FALSE`), `estimates_used` (`family_spec$estimates`),
#'   `mean_if` (`N x K`, `.treat_coef_mean_if(...) %*% Psi` computed after the
#'   selected-support Gram invertibility check in `.build_regression_if()`),
#'   and `A_db`, `cell_diag`, `lambda_c_used` and `lambda_cv`, each `NULL`.
#' @keywords internal
#' @noRd
.simultaneous_bootstrap_regression_fixedp <- function(fit_ctx, family_spec) {
	X_final <- fit_ctx$X_final
	y_final <- fit_ctx$y_final
	N <- fit_ctx$N
	T <- fit_ctx$T
	treat_inds <- fit_ctx$treat_inds
	sel_feat_inds <- fit_ctx$sel_feat_inds
	sel_treat_inds_shifted <- fit_ctx$sel_treat_inds_shifted
	K <- family_spec$K
	Psi <- family_spec$Psi
	# Fixed-p: selected support + zero-padded Psi_full. FETWFE/BETWFE select a
	# subset (`sel_feat_inds`); etwfe/twfeCovs use the full design.
	if (any(!is.na(sel_feat_inds))) {
		X_sel <- X_final[, sel_feat_inds, drop = FALSE]
		Psi_full <- matrix(0, length(sel_feat_inds), K)
		treat_pos <- match(
			treat_inds[sel_treat_inds_shifted],
			sel_feat_inds
		)
		Psi_full[treat_pos, ] <- Psi
	} else {
		X_sel <- X_final
		Psi_full <- matrix(0, ncol(X_final), K)
		Psi_full[treat_inds[sel_treat_inds_shifted], ] <- Psi
	}
	F_mat <- .build_regression_if(X_sel, y_final, N, T, Psi_full)
	mean_if <- .treat_coef_mean_if(
		X_ints = fit_ctx$X_ints,
		X_final = X_final,
		beta_hat = fit_ctx$beta_hat,
		treat_inds = treat_inds,
		treat_int_inds = fit_ctx$treat_int_inds,
		sel_feat_inds = sel_feat_inds,
		sig_eps_sq = fit_ctx$sig_eps_sq,
		sig_eps_c_sq = fit_ctx$sig_eps_c_sq,
		N = N,
		T = T,
		G = fit_ctx$G
	) %*%
		Psi
	list(
		F_mat = F_mat,
		estimates_used = family_spec$estimates,
		mean_if = mean_if,
		A_db = NULL,
		cell_diag = NULL,
		lambda_c_used = NULL,
		lambda_cv = NULL
	)
}

#' Warn when a high-dimensional bootstrap direction is unreliable
#'
#' @description
#' The bootstrap's feasibility warning. On a high-dimensional `F_mat`
#' (`attr(F_mat, "highdim")` is `TRUE`), warns when any per-effect nodewise
#' direction, or any per-cell propensity direction in `cell_diag`, did not meet
#' its KKT feasibility constraint (`.riesz_feasible()`) or did not converge.
#' Does nothing on a fixed-p `F_mat`.
#' @param F_mat The regression IF matrix from a regression-channel helper; on
#'   the high-dimensional path it carries the per-effect `diagnostics`
#'   attribute.
#' @param cell_diag The per-cell propensity-direction diagnostics
#'   (`feasibility` / `converged` / `lambda_node`), or `NULL`.
#' @return `invisible(NULL)`.
#' @keywords internal
#' @noRd
.warn_simultaneous_bootstrap_feasibility <- function(F_mat, cell_diag) {
	if (isTRUE(attr(F_mat, "highdim"))) {
		dg <- attr(F_mat, "diagnostics")
		bad <- !.riesz_feasible(dg$feasibility, dg$lambda_node) |
			!dg$converged
		if (!is.null(cell_diag)) {
			bad <- c(
				bad,
				!.riesz_feasible(
					cell_diag$feasibility,
					cell_diag$lambda_node
				) |
					!cell_diag$converged
			)
		}
		if (any(bad)) {
			warning(
				"simultaneousCIs(): ",
				sum(bad),
				" of ",
				length(bad),
				" high-dimensional nodewise debiasing direction(s) (effect and/or ",
				"cohort-cell) did not meet the feasibility constraint / converge; ",
				"those simultaneous bands may be unreliable. Raise `riesz_max_iter` ",
				"and/or `lambda_c` and inspect the returned `feasibility` / ",
				"`converged` (per-effect) and `propensity_feasibility` / ",
				"`propensity_converged` (per-cohort-cell) diagnostics.",
				call. = FALSE
			)
		}
	}
	invisible(NULL)
}

#' Single-step max-T adjusted p-values of the bootstrap band
#'
#' @description
#' Floored at the pointwise two-sided p-value (#393).
#' @param bc The list `.simultaneous_bootstrap_crit()` returns.
#' @param estimates_used Numeric, length `K`; the band center.
#' @return Numeric, length `K`: the adjusted p-values, `NA` for an effect
#'   `bc$nondeg` classes degenerate.
#' @keywords internal
#' @noRd
.simultaneous_bootstrap_adjusted_p <- function(bc, estimates_used) {
	ses <- bc$ses
	if (length(ses) == 0L) {
		return(numeric(0))
	}
	# Degenerate effects (`!bc$nondeg`) get finite bands from `ses` but `NA`
	# adjusted p-values. When `boot_max` is NULL (<= 1 non-degenerate effect),
	# return the pointwise `.compute_p_values()` directly.
	pw_p <- ifelse(
		bc$nondeg,
		.compute_p_values(estimates_used, ses),
		NA_real_
	)
	if (is.null(bc$boot_max)) {
		return(pw_p)
	}
	# `& ses > 0` is a floating-point belt since `nondeg` implies `ses > 0`.
	t_stat <- ifelse(bc$nondeg & ses > 0, abs(estimates_used) / ses, NA_real_)
	adjusted_p_values <- vapply(
		t_stat,
		function(t) if (is.na(t)) NA_real_ else mean(bc$boot_max >= t),
		numeric(1)
	)
	# Floor at pointwise two-sided p (#393) -- dual of the crit floor in
	# `.simultaneous_bootstrap_crit()` (NA-preserving via `pmax(NA, NA)`).
	pmax(adjusted_p_values, pw_p)
}

#' Attach the high-dimensional diagnostics to a bootstrap band
#'
#' @description
#' When `isTRUE(attr(F_mat, "highdim"))`, unpacks `attr(F_mat, "diagnostics")`
#' and delegates field attachment to `.attach_highdim_diagnostics()`; returns
#' `out` unchanged otherwise.
#' @inheritParams .warn_simultaneous_bootstrap_feasibility
#' @param out The `"simultaneous_cis"` list from
#'   `.assemble_simultaneous_cis_result()`.
#' @param lambda_c The requested node-penalty constant, `boot_opts$lambda_c`.
#' @param lambda_c_used,lambda_cv The regression-channel helper's return fields
#'   of those names; see `.simultaneous_bootstrap_regression_highdim()`.
#' @return `out`, with high-dimensional fields appended when applicable.
#' @keywords internal
#' @noRd
.attach_simultaneous_bootstrap_diagnostics <- function(
	out,
	F_mat,
	lambda_c,
	lambda_c_used,
	lambda_cv,
	cell_diag
) {
	if (isTRUE(attr(F_mat, "highdim"))) {
		d <- attr(F_mat, "diagnostics")
		out <- .attach_highdim_diagnostics(
			out = out,
			feasibility = d$feasibility,
			converged = d$converged,
			lambda_node = d$lambda_node,
			lambda_c = lambda_c,
			lambda_c_used = lambda_c_used,
			lambda_cv = lambda_cv,
			cell_diag = cell_diag
		)
	}
	out
}
