# Multiplier-bootstrap simultaneous bands for simultaneousCIs() (#142, Phase 1).
#
# An alternative to the analytic `mvtnorm::qmvnorm()` critical value: perturb the
# per-unit influence-function (IF) matrix `F` (N_units x K) with random
# multipliers and read the sup-t critical value off the bootstrap distribution
# (Chernozhukov-Chetverikov-Kato 2013). Asymptotically equivalent to the analytic
# band under the paper's tight-Gaussianity, with three practical edges: it scales
# to large families (where `qmvnorm` strains), it is heteroskedasticity/cluster
# robust by construction (the empirical per-unit IF), and it is the path that
# generalizes to the high-dimensional regime (Phase 2, where the analytic Gram
# inverse does not exist).
#
# Phase 1 covered the regression-channel families (`cohort`,
# `all_post_treatment`, `custom`), where the cohort-probability variance term
# `Sigma_2` is zero, so `F = F_reg`. Phase 2 added the `event_study` family (the
# per-unit propensity IF `F_pi`) and the high-dimensional (`p >= NT`) regime --
# including their combination (high-dim `event_study` uses BOTH channels), and
# the high-dim band center is debiased (the high-dimensional FETWFE theory) on an internal q=1
# fused-lasso nuisance (#303), not the raw q<1 bridge.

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
#'   first, because its range branch precedes `seed`'s integrality branch --- a
#'   reordering relative to pre-#440, where a bad `seed` alongside an
#'   out-of-range `B` reported the `seed` message (#440).
#' @param B,seed The arguments to validate.
#' @param fn_name Character; the caller's name, for the error message prefix.
#' @return `B` coerced to integer.
#' @keywords internal
#' @noRd
.validate_boot_args <- function(B, seed, fn_name) {
	if (
		!is.numeric(B) ||
			length(B) != 1L ||
			is.na(B) ||
			B < 1 ||
			B != round(B)
	) {
		stop(
			sprintf("%s(): `B` must be a single positive integer.", fn_name),
			call. = FALSE
		)
	}
	# `Inf` slips through the branch above entirely -- `Inf < 1` is FALSE and
	# `Inf != round(Inf)` is FALSE -- and reaches `as.integer()`. The
	# `!is.finite()` term inside `.exceeds_integer_max()` is what catches it.
	# Using the shared abs()-based predicate here is also deliberately
	# defensive: the positivity branch above already establishes `B >= 1`, but
	# if it is ever reordered, relaxed, or moved behind a flag, this predicate
	# still rejects a huge negative `B`, where a bare `>` would pass it to
	# `as.integer()` and reproduce the `NA_integer_` bug this branch exists to
	# fix. (#440)
	if (.exceeds_integer_max(B)) {
		stop(
			sprintf("%s(): `B` %s.", fn_name, .format_int_max_range(B)),
			call. = FALSE
		)
	}
	if (
		!is.null(seed) &&
			(!is.numeric(seed) ||
				length(seed) != 1L ||
				is.na(seed) ||
				seed != round(seed))
	) {
		stop(
			sprintf("%s(): `seed` must be NULL or a single integer.", fn_name),
			call. = FALSE
		)
	}
	# Keeps the friendly `fn_name`-flavored front door for the bootstrap path,
	# rather than falling through to `.apply_seed()`'s generic wording several
	# frames later. (#440)
	if (!is.null(seed) && .exceeds_integer_max(seed)) {
		stop(
			sprintf("%s(): `seed` %s.", fn_name, .format_int_max_range(seed)),
			call. = FALSE
		)
	}
	as.integer(B)
}

#' Per-unit regression influence-function matrix `F_reg` (N_units x K), fixed-p
#'
#' @description
#' For each effect `k`, the per-unit regression IF is
#' `F_reg[i, k] = sum_t (x_{it}' v_k) * resid_{it}`, vectorized as
#' `F_reg = XEps %*% V` with `XEps = rowsum(X_sel_c * resid, unit)` and
#' `v_k = solve(Sig, Psi_full[,k])`, `Sig = X_sel_c'X_sel_c / n`. `resid` are the
#' OLS-refit residuals on the (centered) selected support, so by construction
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
	X_sel_c <- scale(X_sel, center = TRUE, scale = FALSE)
	# OLS-refit residuals on the selected support (matches
	# .compute_cluster_robust_sandwich; the intercept is absorbed by centering).
	resid <- stats::lm.fit(cbind(1, X_sel), y[seq_len(n)])$residuals
	unit <- rep(seq_len(N), each = T)
	XEps <- rowsum(X_sel_c * resid, group = unit, reorder = FALSE) # N x p_sel
	Sig <- crossprod(X_sel_c) / n
	K <- ncol(Psi_full)
	V <- matrix(0, ncol(X_sel_c), K)
	# Route a singular centered Gram through an actionable message rather than
	# solve()'s bare LAPACK "system is computationally singular" error, matching
	# the analytic path's getGramInv() "not invertible" handling (#403).
	tryCatch(
		for (k in seq_len(K)) {
			V[, k] <- solve(Sig, Psi_full[, k])
		},
		error = function(e) {
			# Carry the original message: this handler catches EVERY error from
			# the loop, not only rank deficiency (a `Psi_full` whose row count
			# does not match the selected support raises "'b' (m x 1) must be
			# compatible with 'a' (p x p)"), and relabeling that as a rank
			# problem would misdirect the diagnosis. (Note: a NON-FINITE entry in
			# `Psi_full` does NOT error here -- `solve()` propagates NA/NaN
			# silently -- so it is not an example of this, #403 review round 4.)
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

#' Per-unit regression IF, high-dimensional (p >= NT) regime (#142 Phase 2)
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
#' Each cell value mirrors `debiasedATT()` (`att_db = sum(a*theta) + mean(score)`,
#' the high-dimensional FETWFE theory): `tau_db[j] = cell_targets[,j]' theta_q1
#' + mean_n((X v_j) * resid)`, with `v_j = riesz_lasso(Sig, cell_targets[,j],
#' lambda_node_j)` -- the SAME q=1 nuisance / residuals / nodewise machinery the
#' regression channel uses (`.build_regression_if_highdim()`). Center and variance
#' share that machinery but are not byte-identical: the band center desparsifies
#' the *pooled* event-time direction (one `riesz_lasso` solve on `targets[,k]`),
#' while the propensity channel pools the *per-cell* debiased values; because
#' `riesz_lasso` is nonlinear in its target the two agree only at leading order
#' (the residual is second-order in the *variance* -- it perturbs the per-effect
#' SE by a few percent on the test fixture -- not a vanishing term in the point
#' estimate). This removes the first-order post-selection inconsistency (a
#' bridge-zeroed cohort contributing 0 vs its O(1) debiased magnitude); the
#' residual is the deliberate scope boundary of #309 (coverage validation #295).
#' Deterministic (no RNG; `riesz_lasso` is deterministic and the nuisance was
#' already data-seeded).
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
	# Same full, uncentered Gram as .build_regression_if_highdim(); the caller
	# hoists and shares it so the regression and propensity channels do ONE
	# O(NT p^2) crossprod, not two (matters at large p, e.g. the #88 run).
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
#' separate from the regression channel's (`xi`): the paper's per-unit IF is
#' `f_i = f_reg,i + f_pi,i` with `Var(f_i) = V_1 + V_2` and ZERO cross-term
#' (proof of Thm C.1, "Step 5 -- verify the cross-covariance vanishes":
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
#'   supplied (the high-dim `event_study` path, #309) it is the DEBIASED cohort
#'   effect matrix and `J_list` / `theta_sel` are ignored; when `NULL` (fixed-p) it
#'   is built from `J_list %*% theta_sel` (post-selection, byte-identical to before).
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
	# A = [a_1 ... a_K] (G x K). Fixed-p / post-selection builds it as
	# a_k = J_list[[k]] %*% theta_sel; the high-dim event_study path (#309) passes a
	# DEBIASED A (desparsified per-cohort-time effects), so a cohort the bridge
	# zeroed contributes its non-zero debiased value to Sigma_2 -- matching the
	# debiased band center rather than 0. The `matrix(., nrow = G)` forcing handles
	# G == 1 (the bare vapply collapses to a length-K vector, which would break
	# A[g, ] indexing for a single treated cohort).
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
	# Centered one-hot e_{W_i} - pi_hat (e = 0 for never-treated). Constant
	# subtracted row c0 = pi_hat' A (length K); cohort-g rows carry A[g, ] - c0
	# (one-hot e_g minus pi_hat), never-treated rows carry -c0.
	c0 <- as.numeric(crossprod(pi_hat, A))
	n_g <- round(N * pi_hat)
	n_never <- N - sum(n_g)
	# `N * pi_hat` must actually be (near-)integral: a corrupted
	# `cohort_probs_overall` with non-integral `N * pi_hat` would otherwise round
	# and silently absorb the residual into the never-treated row. The old
	# `sum(n_g) + n_never != N` check was identically FALSE (n_never = N -
	# sum(n_g)) and never bit; `abs(N * pi_hat - n_g)` does (#403).
	#
	# The tolerance needs BOTH a floor and a CEILING, and the ceiling is the
	# load-bearing half:
	#   Ceiling (0.25). `n_g = round(N * pi_hat)`, so `abs(N * pi_hat - n_g)` is
	#     <= 0.5 BY CONSTRUCTION. Any tolerance that reaches 0.5 therefore makes
	#     this condition identically FALSE -- the same dead-guard defect the
	#     check replaced, just at the other end of the range. A bare
	#     `sqrt(.Machine$double.eps) * N` reaches 0.5 at N = 2^25 = 33,554,432,
	#     so it silently stopped guarding large panels; `min(0.25, .)` cannot.
	#   Body (`8 * N * eps`). `pi_hat` always arrives as `n_g / N` (see
	#     `.compute_cohort_probs()`), so the only LEGITIMATE deviation is the
	#     `N * (n_g / N) - n_g` round-trip error, bounded by `n_g * eps <= N *
	#     eps`. Measured: exactly 0 on real fits; exhaustively over every
	#     `(N <= 5000, n_g <= N)` the worst case is 4.5e-13, and sampling up to
	#     N = 1e12 leaves >= 16x headroom under `8 * N * eps`.
	#   Floor (`sqrt(.Machine$double.eps)`). Dominates for N < 2^23 = 8,388,608,
	#     preserving the pre-existing small-N behavior so this cannot introduce a
	#     NEW false positive on any panel size seen in practice.
	# Genuine corruption produces an O(1) deviation, orders of magnitude above
	# either end. (#403)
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
#' Given the per-unit regression IF matrix `F` (`N x K`) and, optionally, the
#' per-unit propensity IF matrix `F_pi` (`N x K`, `event_study` only), draws `B`
#' multiplier-bootstrap replicates of the studentized max-statistic
#' `T_b = max_k |sum_i xi_i F[i,k] + sum_i eta_i F_pi[i,k]| / sd_k`,
#' `sd_k = sqrt(css_reg_k + css_pi_k)` (`css_* = colSums(F_*^2)`), and returns the
#' `(1 - alpha)` quantile as the simultaneous critical value, along with the
#' per-effect standard errors. The two channels use INDEPENDENT multiplier
#' streams (`xi` for regression, `eta` for propensity), reproducing the paper's
#' zero-cross-term `Var(f_i) = V_1 + V_2` (Thm C.1 Step 5). Effects
#' `.band_nondegenerate()` classes degenerate are excluded from the max.
#'
#' When `F_pi_mat` is `NULL` (all non-event_study families, both regimes) the
#' `eta` stream is NOT drawn and the draw is byte-identical to the single-channel
#' Phase-1/2 behavior.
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
	css_reg <- colSums(F_mat^2) # regression-channel crossprod diagonal
	css_pi <- if (is.null(F_pi_mat)) {
		rep(0, K) # no propensity channel (non-event_study families)
	} else {
		colSums(F_pi_mat^2)
	}
	col_ss <- css_reg + css_pi # combined sd_k^2 = diag(Sigma_1) + diag(Sigma_2)
	# Degeneracy uses the COMBINED column sums, so a propensity-only-variance
	# effect is not dropped. `col_ss` sits on `n^2` times the variance scale, so
	# `.band_nondegenerate()` gets the reference on that scale too.
	nondeg <- .band_nondegenerate(col_ss, n_obs_sq * var_ref, w2)
	sd_k <- sqrt(col_ss)
	# Per-effect SE. The regression channel: crossprod(F)/n^2 = cluster Sigma_1 /
	# cadjust, so the matching SE restores the finite-sample factor
	# cadjust = N/(N-1). The propensity channel's multinomial Sigma_2 carries NO
	# cadjust (the anchor colSums(F_pi^2)/n^2 == diag(Sigma_2) is exact), so
	# cadjust is applied to the regression channel ONLY -- the unique scaling that
	# makes the event_study bootstrap SE equal the analytic cluster event_study SE
	# to machine precision. cadjust is deliberately NOT applied to the
	# studentization (`col_ss` above): the sup-t `crit` below calibrates on the
	# empirical per-unit IF correlation cov2cor(Sigma_1 + Sigma_2). For the
	# Sigma_2 = 0 families that equals the analytic cluster correlation (a uniform
	# scale cancels in cov2cor); for event_study (Sigma_2 != 0) it differs from
	# the analytic qmvnorm's cov2cor(cadjust*Sigma_1 + Sigma_2) by an O(1/N)
	# weighting shift (see #302 for the optional exact-match draw scaling). The
	# high-dimensional channel reuses the same cadjust for uniformity -- making
	# its bands marginally (N/(N-1)) wider than debiasedATT's regression SE, which
	# omits it; harmless, and -> 1 as N grows.
	cadjust <- N / (N - 1)
	ses <- sqrt((cadjust * css_reg + css_pi) / n_obs_sq)

	draw_boot <- function() {
		Xi <- .draw_multipliers(N, B, multiplier) # N x B
		G <- crossprod(F_mat[, nondeg, drop = FALSE], Xi) # K_nd x B
		# Independent propensity-channel multiplier stream `eta`, drawn ONLY when
		# F_pi is present and placed AFTER the `xi` draw so the single-channel
		# (F_pi = NULL) RNG stream is byte-identical to Phase 1/2.
		if (!is.null(F_pi_mat)) {
			Eta <- .draw_multipliers(N, B, multiplier) # N x B, independent of Xi
			G <- G + crossprod(F_pi_mat[, nondeg, drop = FALSE], Eta)
		}
		apply(abs(G) / sd_k[nondeg], 2, max) # length-B sup-t sample T_b
	}
	# With 0 or 1 non-degenerate effect the sup-t statistic reduces to the
	# pointwise |Z|/sd, whose 1-alpha quantile is exactly qnorm(1 - alpha/2); use
	# it directly rather than the Monte-Carlo estimate (which can dip below the
	# pointwise value and make a K=1 band anti-conservative) -- and skip the draw
	# entirely (drawing would also take max() over an empty set when every effect
	# is degenerate). `boot_max = NULL` signals this branch to the caller.
	if (sum(nondeg) <= 1L) {
		crit <- stats::qnorm(1 - alpha / 2)
		boot_max <- NULL
	} else {
		# Conv A: a non-NULL seed gives reproducible draws and is restored
		# afterward; a NULL seed draws from the ambient RNG (do NOT wrap -- that
		# would re-seed).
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
		# Floor the Monte-Carlo sup-t quantile at the pointwise Gaussian value
		# (#393). The true sup-t quantile is >= qnorm(1 - alpha/2) (a sup over
		# K >= 1 standardized effects stochastically dominates a single |Z|), but
		# the B-draw MC estimate can dip below it under strong cross-effect
		# correlation, returning a "simultaneous" band strictly inside its own
		# pointwise band. Mirrors the K <= 1 branch above and the scalar wild-
		# bootstrap floor (`.debiased_att_wild_boot()`, #363). Free when the MC
		# estimate is already >= z.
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
#' Jacobians (`family_spec$J_list`), then returns `.simultaneous_cis_bootstrap()`.
#' It reads the fitted object only for the high-dimensional directions, and
#' calls no precondition: the bootstrap route enters through
#' `simultaneousCIs()`'s methods, which validate the object first.
#' @inheritParams .simultaneous_cis_bootstrap
#' @param x The fitted object.
#' @param highdim_fetwfe_bootstrap Logical scalar; `.simultaneous_cis_impl()`'s
#'   step-7 flag, `TRUE` for a `p >= NT` `fetwfe` fit.
#' @param family_spec As for `.simultaneous_cis_bootstrap()`, without `J_list`,
#'   which this helper adds.
#' @param psi_tes_mat Numeric `K x num_treats`; row `k` is the contrast that
#'   picks effect `k` out of the treatment-effect vector.
#' @param first_inds,cohort_offsets_int The cohort-block starts and cohort
#'   offsets from `.resolve_cohort_offsets_and_first_inds()`.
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
	# High-dimensional full `p >= NT`: build the per-effect full theta-space
	# directions `targets = A' a_beta` (A the inverse fusion transform), the
	# input to the full-design desparsified construction. The desparsified path
	# is FETWFE-only (the only estimator with a regularized `p >= NT` fit); a
	# non-fetwfe `p >= NT` fit (e.g. betwfe) leaves `targets` NULL and falls
	# through to the fixed-p selected-support construction, after the
	# post-selection warning at `.simultaneous_cis_impl()`'s step 7b (#433).
	# Fixed-p (`p < NT`) likewise leaves `targets` NULL.
	targets <- NULL
	cell_targets <- NULL
	a_att <- NULL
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
		targets <- crossprod(A, a_beta_mat) # p x K full theta-space directions
		# Per-cell full theta-space directions (#309): cell_targets[, j] =
		# A' e_{treat_inds[j]}, the direction whose debiased value is the
		# desparsified per-cohort-time effect tau_db_j. Only the event_study
		# propensity channel needs them (its Sigma_2 must be desparsified too).
		if (identical(family, "event_study")) {
			E_cells <- matrix(0, p, num_treats)
			E_cells[cbind(treat_inds, seq_len(num_treats))] <- 1
			cell_targets <- crossprod(A, E_cells) # p x num_treats
		}
		# Overall-ATT theta-space direction (cohort_probs-weighted), the direction
		# the shared CV penalty constant is selected on (#295 D2: one lambda_c for
		# point + band). `.build_att_beta_direction()` builds it for debiasedATT()
		# too; its roxygen says what that sharing guarantees under
		# `lambda_c = "cv"`.
		a_beta_att <- .build_att_beta_direction(
			first_inds = first_inds,
			num_treats = num_treats,
			G = G,
			p = p,
			treat_inds = treat_inds,
			cohort_probs = x$cohort_probs
		)
		a_att <- as.numeric(crossprod(A, a_beta_att))
	}
	# event_study carries the non-zero cohort-probability (propensity)
	# variance channel Sigma_2: build the SAME per-effect Jacobian list the
	# analytic path uses (`.simultaneous_cis_impl()`'s step 10) so the bootstrap
	# propensity IF and the analytic Sigma_2 are provably consistent. NULL for
	# the other families (Sigma_2 = 0). On an empty selected support
	# (`d_inv_treat_sel = NULL`, the #304 fall-through; see
	# `.simultaneous_cis_impl()`'s step 8) the propensity channel uses the
	# debiased `j_cells` / `A_db` instead
	# (`.simultaneous_bootstrap_regression_highdim()`), NOT this `J_list`, so skip
	# the build (it would otherwise crash on `ncol(NULL)` in
	# `.build_j_list_for_family`).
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
	# Cell-space cohort-weight Jacobians (#309): the SAME coefficients as J_list
	# but on the identity per-cell map (`d_inv_treat_sel = I`), so the high-dim
	# propensity channel can re-pool the debiased per-cell effects as
	# A_db[, k] = j_cells[[k]] %*% tau_db. Only built for high-dim event_study
	# (cell_targets non-NULL); NULL otherwise -> fixed-p post-selection path.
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
	.simultaneous_cis_bootstrap(
		boot_opts = boot_opts,
		fit_ctx = fit_ctx,
		family_spec = c(family_spec, list(J_list = J_list)),
		highdim_spec = list(
			targets = targets,
			a_att = a_att,
			cell_targets = cell_targets,
			j_cells = j_cells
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
#' fields. The regression-channel families (`cohort` / `all_post_treatment` /
#' `custom`) have zero cohort-probability variance, so `F = F_reg` and
#' `F_pi = NULL`. The `event_study` family additionally carries the per-unit
#' propensity IF `F_pi` (`.build_propensity_if()`), perturbed with its own
#' independent multiplier stream (the two-channel `Sigma = Sigma_1 + Sigma_2`
#' bootstrap), from `family_spec$J_list`, `fit_ctx$theta_sel`,
#' `fit_ctx$cohort_probs_overall` and `fit_ctx$G`. The propensity channel
#' composes regime-agnostically, so high-dim `event_study` (the desparsified
#' `targets` path) carries `F_pi` too. Each regime's regression IF and band
#' center come from its own helper, `.simultaneous_bootstrap_regression_highdim()`
#' or `.simultaneous_bootstrap_regression_fixedp()`.
#' @param boot_opts Named list of the bootstrap controls, as
#'   `.simultaneous_cis_impl()` validated them: `alpha` (numeric scalar), `B`
#'   (integer, from `.validate_boot_args()`), `seed` (`NULL` or a single
#'   integer), `multiplier` (`"rademacher"`, `"mammen"` or `"webb"`), `lambda_c`
#'   (a positive number or `"cv"`), `riesz_max_iter` (integer, from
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
#'   `.build_propensity_if()`) and `var_ref` (numeric scalar; see
#'   `.simultaneous_bootstrap_crit()`'s `var_ref`).
#' @param family_spec Named list describing the effect family, from
#'   `.simultaneous_cis_impl()` except `J_list`, which
#'   `.simultaneous_cis_bootstrap_dispatch()` adds: `family` (character), `K`
#'   (integer, the number of effects), `Psi` (the effect contrasts on the
#'   selected treatment cells, from the impl's stage 8), `estimates` (numeric,
#'   length `K`; the family's point estimates), `effect_labels` (character,
#'   length `K`), `pointwise_crit` and `bonferroni_crit` (numeric scalars), `w2`
#'   (see `.simultaneous_bootstrap_crit()`'s `w2`) and `J_list` (the per-effect
#'   cohort-weight Jacobians from `.build_j_list_for_family()`; `NULL` unless
#'   `family` is `"event_study"` with a non-empty selected support).
#' @param highdim_spec Named list of the full-design directions of the
#'   high-dimensional `fetwfe` regime, from
#'   `.simultaneous_cis_bootstrap_dispatch()`: `targets` (`p x K`), `a_att`
#'   (length `p`; the overall-ATT direction that `lambda_c = "cv"` selects on),
#'   `cell_targets` (`p x num_treats`) and `j_cells` (the per-effect
#'   cohort-weight Jacobians on the identity cell map). Every field is `NULL`
#'   outside that regime, and `cell_targets` and `j_cells` are `NULL` unless
#'   `family` is `"event_study"`.
#' @keywords internal
#' @noRd
.simultaneous_cis_bootstrap <- function(
	boot_opts,
	fit_ctx,
	family_spec,
	highdim_spec
) {
	# Regime dispatch. `highdim_spec$targets` (the full-design per-effect
	# theta-space directions) is non-NULL iff the caller detected the
	# high-dimensional full `p >= NT` regime: use the full-design desparsified
	# construction (#31 generalized to K effects -- uniformly valid, NOT
	# post-selection). Otherwise the fixed-p selected-support construction
	# (Phase 1).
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

	# Propensity (cohort-probability) channel `F_pi`: non-zero only for the
	# event_study family, whose pooled event-time effects weight cohorts by the
	# estimated cohort probabilities. Built for event_study in BOTH
	# regimes from the same `J_list` / `Sigma_pi` the analytic `Sigma_2` uses.
	# NULL for the other families (`Sigma_2 = 0`); see
	# `.simultaneous_bootstrap_crit()` for what that means for the draw.
	#
	# FIXED-P passes the post-selection effects (`A = NULL` -> the helper builds
	# `A = J_list %*% theta_sel`): the selected estimate is unbiased by selection
	# consistency, so the bootstrap and analytic `Sigma_2` agree to machine
	# precision.
	#
	# HIGH-DIM (#309) passes the DEBIASED per-cohort effect matrix `A_db` (built
	# by `.simultaneous_bootstrap_regression_highdim()` from desparsified per-cell
	# `tau_db`), so a cohort the bridge zeroed contributes its non-zero debiased
	# value to `Sigma_2` -- matching the debiased band CENTER. (A_db is NULL on
	# the high-dim path only if the caller did not supply `cell_targets`, in
	# which case it safely falls back to post-selection.)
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

	# Band center `estimates_used`, from the regime's regression-channel helper.
	# Both the band endpoints AND the adjusted-p `t_stat`
	# (`.simultaneous_bootstrap_adjusted_p()`) use it, so "outside band iff
	# adjusted p < alpha" stays exact.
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
#' q=1 nuisance, resolves the node-penalty constant (by `.cv_lambda_node()` when
#' `boot_opts$lambda_c` is `"cv"`), builds the regression IF with
#' `.build_regression_if_highdim()`, debiases the band center, and, for
#' `event_study`, builds the debiased per-cohort effect matrix `A_db` that the
#' propensity channel uses.
#' @inheritParams .simultaneous_cis_bootstrap
#' @return A list: `F_mat` (`N x K`, attribute `highdim = TRUE`),
#'   `estimates_used` (the length-`K` debiased band center), `A_db` (`G x K`;
#'   `NULL` unless `family_spec$family` is `"event_study"` and
#'   `highdim_spec$cell_targets` is non-`NULL`), `cell_diag` (the per-cell
#'   nodewise diagnostics `feasibility` / `converged` / `lambda_node`; `NULL`
#'   whenever `A_db` is), `lambda_c_used` (the resolved node-penalty constant)
#'   and `lambda_cv` (`.cv_lambda_node()`'s return when `boot_opts$lambda_c` is
#'   `"cv"`, else `NULL`).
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
	lambda_cv <- NULL
	# High-dim nuisance (#303): an internal q=1 fused lasso (NOT the q<1 bridge
	# theta_hat), the SAME nuisance debiasedATT() uses -- its l1 rate is what
	# the high-dimensional FETWFE theory controls the orthogonalization remainder
	# through.
	theta_q1 <- .fit_q1_nuisance(X_final, y_final[seq_len(n)], N, T)
	# q=1 residuals over the FULL design (debiasedATT convention).
	resid_q1 <- as.numeric(
		y_final[seq_len(n)] - theta_q1[1] - X_final %*% theta_q1[-1]
	)
	# Hoist the full Gram once and share it across every high-dim channel -- the
	# regression IF, the CV penalty selection (#295), and the per-cell propensity
	# desparsification (#309) -- so they do ONE O(NT p^2) crossprod, not several.
	Sig_hd <- crossprod(X_final) / n
	# Resolve the node-penalty constant ONCE on the overall-ATT direction (#295
	# D2: one `lambda_c` serves the point estimate AND every band effect).
	# `.simultaneous_cis_bootstrap_dispatch()` builds `a_att` with
	# `.build_att_beta_direction()`, which debiasedATT() also calls; that helper's
	# roxygen says what the sharing guarantees under `lambda_c = "cv"`. Each
	# effect's `lambda_node_k` then scales the shared constant by its own
	# `max(|a_k|)` inside `.build_regression_if_highdim()`. The SAME resolved
	# `lambda_c_used` also scales the #309 per-cell propensity directions
	# (`.build_debiased_treat_cells_highdim()`) -- D2's "one constant" extended to
	# the propensity channel. NB: the CV feasibility gate is on the overall-ATT
	# direction `a_att` only, so a per-cell propensity direction is not
	# guaranteed KKT-feasible at this shared constant; that is surfaced by the
	# per-cell `propensity_feasibility` / `converged` diagnostics and the per-fit
	# feasibility warning (a #88 coverage consideration).
	lambda_c_used <- lambda_c
	if (identical(lambda_c, "cv")) {
		lambda_cv <- .cv_lambda_node(
			Sig_hd,
			a_att,
			X_final,
			N,
			T,
			riesz_max_iter = riesz_max_iter,
			riesz_tol = riesz_tol,
			cv_time_budget = cv_time_budget
		)
		lambda_c_used <- lambda_cv$lambda_c
	}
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
	# Debias the band center (the high-dimensional FETWFE theory): the q=1
	# plug-in plus the per-effect desparsified correction `colSums(F_mat)/(N*T)`
	# (`debiasedATT()`'s `mean(score)`, the per-effect generalization of
	# `att_db = sum(a*theta) + mean(score)`), so `estimates_used` equals
	# `debiasedATT()$att` for the matching overall-ATT contrast. The q=1 plug-in
	# `crossprod(targets, theta_q1[-1])` is the per-effect generalization of
	# `sum(a_theta * theta)`. Centering on the post-selection bridge estimate
	# instead would carry the selection bias (variance -> 0 with N, bias does
	# not) and undercover.
	estimates_q1 <- as.numeric(crossprod(targets, theta_q1[-1]))
	estimates_used <- estimates_q1 + colSums(F_mat) / (N * T)
	# Desparsify the propensity channel too (#309): for event_study, build the
	# DEBIASED per-cohort effect matrix A_db so Sigma_2 matches the debiased
	# center (a bridge-zeroed cohort contributes its non-zero debiased value,
	# not 0). Per-cell `tau_db` reuses the SAME q=1 nuisance / residuals /
	# nodewise machinery as the band center; A_db re-pools them through the
	# cohort-weight Jacobian coefficients `j_cells` (built on the identity
	# per-cell map, so A_db[g, k] = (j_cells[[k]] %*% tau_db)[g]).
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
	# Fixed-p: the selected estimate is unbiased (selection consistency), so the
	# band centers on the bridge estimate.
	list(
		F_mat = F_mat,
		estimates_used = family_spec$estimates,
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
	# High-dimensional regime: warn if any per-effect nodewise
	# direction did not meet its KKT feasibility constraint or converge (its band
	# may be unreliable; the returned diagnostics flag which effects).
	if (isTRUE(attr(F_mat, "highdim"))) {
		dg <- attr(F_mat, "diagnostics")
		bad <- !.riesz_feasible(dg$feasibility, dg$lambda_node) |
			!dg$converged
		# Fold in the per-cell propensity-channel directions (#309): they also feed
		# the band (through Sigma_2), so an infeasible cell direction is equally a
		# reliability flag.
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
#' The exact dual of the bootstrap band, floored at the pointwise two-sided
#' p-value (#393).
#' @param bc The list `.simultaneous_bootstrap_crit()` returns.
#' @param estimates_used Numeric, length `K`; the band center.
#' @return Numeric, length `K`: the adjusted p-values, `NA` for an effect
#'   `bc$nondeg` classes degenerate.
#' @keywords internal
#' @noRd
.simultaneous_bootstrap_adjusted_p <- function(bc, estimates_used) {
	ses <- bc$ses
	# Single-step max-T adjusted p-values, the exact dual of the band. With > 1
	# non-degenerate effect: from the bootstrap sup-t distribution,
	# p_k = mean_b{ T_b >= |estimate_k| / se_k }. With a single non-degenerate
	# effect `boot_max` is NULL and the band uses the exact qnorm crit, so the
	# matching dual is the two-sided normal p-value 2 * pnorm(-|z|) (mirrors the
	# analytic K = 1 path; keeps "outside band iff adjusted p < alpha" exact).
	# Degeneracy semantics (#325): the band endpoints use `ses` directly (finite
	# for every effect), while the adjusted p-value gates on `bc$nondeg`
	# (`.band_nondegenerate()` on the combined column sums `col_ss`). So an
	# effect classified degenerate (`nondeg = FALSE`) still gets a finite band
	# from its `ses`, yet an `NA` adjusted p-value: the package's
	# degenerate-effect convention, not an inconsistency. The two gates cannot
	# disagree the other way: `nondeg` implies
	# `col_ss > 0`, and `ses^2 = (cadjust*css_reg + css_pi)/n^2 >= col_ss/n^2 > 0`
	# since `cadjust >= 1`, so `ses > 0` whenever `nondeg` -- the `& ses > 0` here is
	# a defensive belt against floating-point only.
	t_stat <- ifelse(bc$nondeg & ses > 0, abs(estimates_used) / ses, NA_real_)
	adjusted_p_values <- if (is.null(bc$boot_max)) {
		2 * stats::pnorm(-abs(t_stat))
	} else {
		vapply(
			t_stat,
			function(t) if (is.na(t)) NA_real_ else mean(bc$boot_max >= t),
			numeric(1)
		)
	}
	# Floor the adjusted p-values at the pointwise two-sided p (#393) -- the dual
	# of the crit floor in `.simultaneous_bootstrap_crit()`. The single-step
	# max-T p is population-level >= the pointwise p (the sup over K >= 1 effects
	# dominates |Z|), but the MC estimate `mean(boot_max >= t)` can dip below it
	# under strong cross-effect correlation. Flooring BOTH crit and the p keeps
	# the documented duality "outside band iff adjusted p < alpha" exact at the
	# boundary. No-op for the K <= 1 branch (already the pointwise value) and
	# NA-preserving for degenerate effects (`t_stat` is NA there -> pmax(NA, NA)).
	pmax(adjusted_p_values, 2 * stats::pnorm(-abs(t_stat)))
}

#' Attach the high-dimensional diagnostics to a bootstrap band
#'
#' @description
#' On a high-dimensional `F_mat`, appends the per-effect nodewise diagnostics,
#' the node-penalty constant used and how it was chosen, the CV diagnostics when
#' `lambda_c = "cv"`, and the per-cell propensity diagnostics when `cell_diag`
#' is non-`NULL`. Returns `out` unchanged on a fixed-p `F_mat`.
#' @inheritParams .warn_simultaneous_bootstrap_feasibility
#' @param out The `"simultaneous_cis"` list from
#'   `.assemble_simultaneous_cis_result()`.
#' @param lambda_c The requested node-penalty constant, `boot_opts$lambda_c`.
#' @param lambda_c_used,lambda_cv The regression-channel helper's return fields
#'   of those names; see `.simultaneous_bootstrap_regression_highdim()`.
#' @return `out`, with the high-dimensional fields appended.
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
	# High-dimensional fits append the per-effect nodewise-direction diagnostics
	# (feasibility = ||Sig v - a||_inf, the KKT certificate; convergence flags;
	# the penalties used). These are aligned with the K effects / CI rows.
	if (isTRUE(attr(F_mat, "highdim"))) {
		d <- attr(F_mat, "diagnostics")
		out$feasibility <- d$feasibility
		out$converged <- d$converged
		out$lambda_node <- d$lambda_node
		# The node-penalty constant actually used (CV-selected when "cv", #295).
		out$lambda_c <- lambda_c_used
		out$lambda_c_selection <- if (identical(lambda_c, "cv")) {
			"cv"
		} else {
			"fixed"
		}
		# When lambda_c = "cv", surface the CV diagnostics (grid, per-grid
		# feasibility / CV losses, and whether the theory-scale fallback fired),
		# matching debiasedATT()'s `$lambda_cv` (one node, resolved on a_att; #402).
		if (!is.null(lambda_cv)) {
			out$lambda_cv <- lambda_cv[c(
				"cv_loss",
				"feasible",
				"mult_grid",
				"fallback",
				"fallback_reason",
				"bailed"
			)]
		}
		# The high-dim event_study propensity channel desparsifies num_treats extra
		# per-cohort-cell directions (#309); they also feed the band (via Sigma_2)
		# and the per-fit feasibility warning, so expose their diagnostics too --
		# otherwise a cell-direction infeasibility trips the warning but has no entry
		# in the per-effect `feasibility` / `converged` the user is told to inspect.
		if (!is.null(cell_diag)) {
			out$propensity_feasibility <- cell_diag$feasibility
			out$propensity_converged <- cell_diag$converged
			out$propensity_lambda_node <- cell_diag$lambda_node
		}
	}
	out
}
