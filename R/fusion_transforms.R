# Fusion-transform matrix generators used by FETWFE: forward/backward
# transforms, their inverses, and full-coefficient analogs.

#' Transform a Full Design Matrix by \( \boldsymbol D_N^{-1} \)
#'
#' @description
#' Post-multiplies the raw stacked panel design matrix by the block-diagonal
#' inverse fusion matrix \(\boldsymbol D_N^{-1}\) from Lemma 3:
#' \deqn{
#'   \boldsymbol D_N^{-1}
#'   = \operatorname{diag}\!\bigl(
#'       (D^{(1)}(G))^{-1},\;
#'       (D^{(1)}(T-1))^{-1},\;
#'       I_{d},\;
#'       (D^{(1)}(G))^{-1}\otimes I_{d},\;
#'       (D^{(1)}(T-1))^{-1}\otimes I_{d},\;
#'       (D^{(2)}(\mathcal G))^{-1},\;
#'       (D^{(2)}(\mathcal G))^{-1}\otimes I_{d}
#'     \bigr).
#' }
#'
#' @details
#' Columns of `X_int` **must** appear in order:
#' (1) cohort FEs (`G`), (2) time FEs (`T - 1`), (3) main covariates (`d`),
#' (4) covariate x cohort (`d * G`), (5) covariate x time (`d * (T - 1)`),
#' (6) base treatment effects (`num_treats`), and
#' (7) covariate x treatment (`d * num_treats`), with interaction blocks
#' interleaved level-major (all `d` covariates per level).
#'
#' @param X_int Numeric `NT x p` original design matrix.
#' @param N,T,G Integers; panel dimensions and number of treated cohorts.
#' @param d Integer; number of time-invariant covariates.
#' @param num_treats Integer; total number of base treatment-effect dummies.
#' @param first_inds Optional integer vector (length `G`) of 1-based starting
#'   indices for each cohort inside the treatment block; computed via
#'   `getFirstInds()` if `NA`.
#' @param fusion_structure Character; `"cohort"` (default) or `"event_study"`
#'   (ignored when `d_inv_treat` is supplied).
#' @param d_inv_treat Optional `num_treats x num_treats` already-inverted
#'   user treatment-effect fusion block (`solve(fusion_matrix)`). Overrides
#'   `fusion_structure` when non-`NULL`.
#' @return Transformed `NT x p` numeric matrix `X_mod`.
#' @keywords internal
#' @noRd
transformXintImproved <- function(
	X_int,
	N,
	T,
	G,
	d,
	num_treats,
	first_inds = NA,
	fusion_structure = "cohort",
	d_inv_treat = NULL
) {
	p <- getP(G = G, T = T, d = d, num_treats = num_treats)
	stopifnot(p == ncol(X_int))
	X_mod <- matrix(as.numeric(NA), nrow = N * T, ncol = p)
	stopifnot(nrow(X_int) == N * T)

	X_mod[, 1:G] <- X_int[, 1:G] %*% genBackwardsInvFusionTransformMat(G)

	X_mod[, (G + 1):(G + T - 1)] <- X_int[, (G + 1):(G + T - 1)] %*%
		genBackwardsInvFusionTransformMat(T - 1)

	if (d > 0) {
		stopifnot(all(is.na(X_mod[, (G + T - 1 + 1):(G + T - 1 + d)])))
		X_mod[, (G + T - 1 + 1):(G + T - 1 + d)] <- X_int[,
			(G + T - 1 + 1):(G + T - 1 + d)
		]

		stopifnot(all(!is.na(X_mod[, 1:(G + T - 1 + d)])))
		stopifnot(all(is.na(X_mod[, (G + T - 1 + d + 1):p])))
	}

	if (any(is.na(first_inds))) {
		first_inds <- getFirstInds(G = G, T = T)
	}

	if (d > 0) {
		for (j in 1:d) {
			# Feature j occupies stride-d columns (level-major interleaving).
			feat_1 <- G + T - 1 + d + j
			feat_R <- G + T - 1 + d + (G - 1) * d + j
			feat_inds_j <- seq(feat_1, feat_R, by = d)
			stopifnot(length(feat_inds_j) == G)

			stopifnot(all(is.na(X_mod[, feat_inds_j])))

			X_mod[, feat_inds_j] <- X_int[, feat_inds_j] %*%
				genBackwardsInvFusionTransformMat(G)
		}
		stopifnot(all(!is.na(X_mod[, 1:(G + T - 1 + d + G * d)])))
		stopifnot(all(is.na(X_mod[, (G + T - 1 + d + G * d + 1):p])))

		for (j in 1:d) {
			feat_1 <- G + T - 1 + d + G * d + j
			feat_T_minus_1 <- G + T - 1 + d + G * d + (T - 2) * d + j
			feat_inds_j <- seq(feat_1, feat_T_minus_1, by = d)
			stopifnot(length(feat_inds_j) == T - 1)

			stopifnot(all(is.na(X_mod[, feat_inds_j])))
			X_mod[, feat_inds_j] <- X_int[, feat_inds_j] %*%
				genBackwardsInvFusionTransformMat(T - 1)
		}
		stopifnot(all(!is.na(X_mod[, 1:(.base_cols(G, T, d))])))
		stopifnot(all(is.na(X_mod[,
			(.base_cols(G, T, d) + 1):p
		])))
	}

	feat_inds <- (.base_cols(G, T, d) + 1):(.base_cols(G, T, d) + num_treats)

	stopifnot(all(is.na(X_mod[, feat_inds])))

	X_mod[, feat_inds] <- X_int[, feat_inds] %*%
		.gen_inv_treat_block(
			num_treats,
			first_inds,
			G,
			fusion_structure,
			d_inv_treat = d_inv_treat
		)

	if (d > 0) {
		for (j in 1:d) {
			inds_j <- seq(j, j + (num_treats - 1) * d, by = d)
			stopifnot(length(inds_j) == num_treats)
			inds_j <- inds_j + .base_cols(G, T, d) + num_treats

			stopifnot(all(is.na(X_mod[, inds_j])))

			X_mod[, inds_j] <- X_int[, inds_j] %*%
				.gen_inv_treat_block(
					num_treats,
					first_inds,
					G,
					fusion_structure,
					d_inv_treat = d_inv_treat
				)

			stopifnot(all(!is.na(X_mod[, inds_j])))
		}
	}

	stopifnot(all(!is.na(X_mod)))
	stopifnot(ncol(X_mod) == p)
	stopifnot(nrow(X_mod) == N * T)

	return(X_mod)
}


#' Back-transform Bridge-Regression Coefficients
#' \( \widehat{\boldsymbol\beta} = \boldsymbol D_N^{-1}\,\widehat{\boldsymbol\theta} \)
#'
#' @description
#' Premultiplies transformed-space estimates `beta_hat_mod` by the block-diagonal
#' \(\boldsymbol D_N^{-1}\) (same 7-block layout as `transformXintImproved()`)
#' to recover original-scale coefficients \(\widehat{\boldsymbol\beta}\).
#'
#' @param beta_hat_mod Numeric vector (length `p`) in transformed coordinates.
#' @param p Integer; total number of columns in the original design matrix.
#' @param T,G,d,num_treats,first_inds,fusion_structure,d_inv_treat As in
#'   `transformXintImproved()`.
#' @return Numeric vector `beta_hat` (length `p`).
#' @references Tibshirani & Taylor (2011), "The Solution Path of the
#'   Generalized Lasso".
#' @keywords internal
#' @noRd
untransformCoefImproved <- function(
	beta_hat_mod,
	T,
	G,
	p,
	d,
	num_treats,
	first_inds = NA,
	fusion_structure = "cohort",
	d_inv_treat = NULL
) {
	stopifnot(length(beta_hat_mod) == p)
	beta_hat <- rep(as.numeric(NA), p)

	if (any(is.na(first_inds))) {
		first_inds <- getFirstInds(G = G, T = T)
	}

	beta_hat[1:G] <- genBackwardsInvFusionTransformMat(G) %*% beta_hat_mod[1:G]

	stopifnot(all(!is.na(beta_hat[1:G])))
	stopifnot(all(is.na(beta_hat[(G + 1):p])))

	beta_hat[(G + 1):(G + T - 1)] <- genBackwardsInvFusionTransformMat(
		T - 1
	) %*%
		beta_hat_mod[(G + 1):(G + T - 1)]

	stopifnot(all(!is.na(beta_hat[1:(G + T - 1)])))
	stopifnot(all(is.na(beta_hat[(G + T):p])))

	if (d > 0) {
		beta_hat[(G + T):(G + T - 1 + d)] <- beta_hat_mod[
			(G + T):(G + T - 1 + d)
		]

		stopifnot(all(!is.na(beta_hat[1:(G + T - 1 + d)])))
		stopifnot(all(is.na(beta_hat[(G + T + d):p])))

		# Level-major interleaved interaction blocks (stride d per feature).
		for (j in 1:d) {
			feat_1 <- G + T - 1 + d + j
			feat_R <- G + T - 1 + d + (G - 1) * d + j
			feat_inds_j <- seq(feat_1, feat_R, by = d)
			stopifnot(length(feat_inds_j) == G)

			stopifnot(all(is.na(beta_hat[feat_inds_j])))

			beta_hat[feat_inds_j] <- genBackwardsInvFusionTransformMat(G) %*%
				beta_hat_mod[feat_inds_j]
			stopifnot(all(!is.na(beta_hat[feat_inds_j])))
		}
		stopifnot(all(!is.na(beta_hat[1:(G + T - 1 + d + G * d)])))
		stopifnot(all(is.na(beta_hat[(G + T - 1 + d + G * d + 1):p])))

		for (j in 1:d) {
			feat_1 <- G + T - 1 + d + G * d + j
			feat_T_minus_1 <- G + T - 1 + d + G * d + (T - 2) * d + j
			feat_inds_j <- seq(feat_1, feat_T_minus_1, by = d)
			stopifnot(length(feat_inds_j) == T - 1)

			stopifnot(all(is.na(beta_hat[feat_inds_j])))

			beta_hat[feat_inds_j] <- genBackwardsInvFusionTransformMat(
				T - 1
			) %*%
				beta_hat_mod[feat_inds_j]
			stopifnot(all(!is.na(beta_hat[feat_inds_j])))
		}
		stopifnot(all(
			!is.na(beta_hat[1:(.base_cols(G, T, d))])
		))
		stopifnot(all(is.na(beta_hat[
			(.base_cols(G, T, d) + 1):p
		])))
	}

	feat_inds <- (.base_cols(G, T, d) + 1):(.base_cols(G, T, d) + num_treats)

	stopifnot(all(is.na(beta_hat[feat_inds])))

	beta_hat[feat_inds] <- .gen_inv_treat_block(
		num_treats,
		first_inds,
		G,
		fusion_structure,
		d_inv_treat = d_inv_treat
	) %*%
		beta_hat_mod[feat_inds]

	if (d > 0) {
		stopifnot(all(
			!is.na(beta_hat[
				1:(.base_cols(G, T, d) + num_treats)
			])
		))
		stopifnot(all(is.na(beta_hat[
			(.base_cols(G, T, d) + num_treats + 1):p
		])))
		for (j in 1:d) {
			inds_j <- seq(j, j + (num_treats - 1) * d, by = d)
			stopifnot(length(inds_j) == num_treats)
			inds_j <- inds_j + .base_cols(G, T, d) + num_treats

			stopifnot(all(is.na(beta_hat[inds_j])))

			beta_hat[inds_j] <- .gen_inv_treat_block(
				num_treats,
				first_inds,
				G,
				fusion_structure,
				d_inv_treat = d_inv_treat
			) %*%
				beta_hat_mod[inds_j]

			stopifnot(all(!is.na(beta_hat[inds_j])))
		}
	}

	stopifnot(all(!is.na(beta_hat)))

	return(beta_hat)
}


#' @title Generate Backward Fusion Transformation Matrix
#' @description Creates the `n_vars x n_vars` backward-difference matrix `D`
#'   with `1` on the diagonal and `-1` on the superdiagonal, so
#'   `theta = D %*% beta` has `theta_i = beta_i - beta_{i+1}` (`i < n_vars`)
#'   and `theta_{n_vars} = beta_{n_vars}`.
#' @param n_vars Integer; matrix dimension.
#' @return Numeric `n_vars x n_vars` matrix.
#' @keywords internal
#' @noRd
genBackwardsFusionTransformMat <- function(n_vars) {
	D <- matrix(0, n_vars, n_vars)

	for (i in 1:n_vars) {
		for (j in 1:n_vars) {
			if (i == j) {
				D[i, j] <- 1
			}
			if (j == i + 1) {
				D[i, j] <- -1
			}
		}
	}

	return(D)
}


#' Inverse "Backwards-Difference" Transformation Matrix  \( \bigl(D^{(1)}(t)\bigr)^{-1} \)
#'
#' @description
#' Upper-triangular `n_vars x n_vars` matrix of 1s inverting `D^{(1)}(t)`
#' (Eq. (14), `genBackwardsFusionTransformMat()`), verified against
#' `D_inv %*% D == I`.
#' @param n_vars Integer; matrix dimension `t`.
#' @return Numeric `n_vars x n_vars` matrix.
#' @keywords internal
#' @noRd
genBackwardsInvFusionTransformMat <- function(n_vars) {
	D_inv <- matrix(0, n_vars, n_vars)

	diag(D_inv) <- 1

	D_inv[upper.tri(D_inv)] <- 1

	stopifnot(nrow(D_inv) == n_vars)
	stopifnot(ncol(D_inv) == n_vars)

	D <- genBackwardsFusionTransformMat(n_vars)
	tol <- 1e-12
	if (!isTRUE(all.equal(D_inv %*% D, diag(n_vars), tolerance = tol))) {
		stop(
			"genBackwardsInvFusionTransformMat(): self-test failed - ",
			"result is not the matrix inverse of D."
		)
	}

	return(D_inv)
}


#' Inverse Two-Way-Fusion Transformation Matrix  \( \bigl(D^{(2)}(\mathcal G)\bigr)^{-1} \)
#'
#' @description
#' Constructs the inverse of the block-lower-triangular two-way fusion matrix
#' \eqn{D^{(2)}(\mathcal G)} from Lemma 3 (Eq. (18); its inverse recreates
#' Eq. (17)): pulls each \(\tau_{g,k}\;(k>0)\) toward \(\tau_{g,k-1}\) within
#' cohort and pulls each cohort's first effect \(\tau_{g,0}\) toward
#' \(\tau_{g-1,0}\).
#'
#' @param n_vars Integer; total number of base treatment effects.
#' @param first_inds Integer vector (length `G`); 1-based column index of each
#'   cohort's first treatment effect inside the treatment block.
#' @param G Integer; number of treated cohorts.
#' @return Numeric `n_vars x n_vars` matrix \(\bigl(D^{(2)}(\mathcal G)\bigr)^{-1}\).
#' @keywords internal
#' @noRd
genInvTwoWayFusionTransformMat <- function(n_vars, first_inds, G) {
	stopifnot(length(n_vars) == 1, n_vars >= 0)
	stopifnot(is.numeric(G), length(G) == 1, G >= 0)
	if (G > 0) {
		stopifnot(is.numeric(first_inds), length(first_inds) == G)
		if (n_vars > 0) {
			stopifnot(first_inds[1] == 1)
			if (G > 1) {
				stopifnot(all(diff(first_inds) > 0))
			}
			stopifnot(first_inds[G] <= n_vars)
		} else {
			stopifnot(G == 0)
		}
	} else {
		stopifnot(length(first_inds) == 0, n_vars == 0)
	}

	D_inv <- matrix(0, nrow = n_vars, ncol = n_vars)

	if (n_vars == 0) {
		return(D_inv)
	}

	# Part 1: fill the \tilde{U} off-diagonal columns (1s from each cohort's
	# first-effect row down to n_vars).
	if (G > 0) {
		for (cohort_idx in 1:G) {
			col_to_fill <- first_inds[cohort_idx]
			D_inv[col_to_fill:n_vars, col_to_fill] <- 1
		}
	}

	# Part 2: fill each cohort's lower-triangular all-ones diagonal block
	# (D^{(1)}(M_c)^{-1})^T.
	if (G > 0) {
		for (cohort_idx in 1:G) {
			block_start_idx <- first_inds[cohort_idx]

			if (cohort_idx < G) {
				block_end_idx <- first_inds[cohort_idx + 1] - 1
			} else {
				block_end_idx <- n_vars
			}

			if (block_start_idx > block_end_idx) {
				next
			}

			for (row_abs in block_start_idx:block_end_idx) {
				D_inv[row_abs, block_start_idx:row_abs] <- 1
			}
		}
	}

	return(D_inv)
}


#' Build the inverse event-study fusion transform matrix \((D^{(2)}_{ES})^{-1}\)
#'
#' Constructs the inverse of the event-study treatment-effect differences matrix
#' \eqn{\boldsymbol{D}^{(2)}_{\mathrm{ES}}(\mathcal G)} of Faletto (2025) Lemma
#' \code{event.study.sing.val.lem} (closed form \code{es.2.inv.exp}). The
#' event-study penalty fuses treatment effects at the same time since treatment
#' (event time \eqn{e = t - g}) across cohorts, in place of the default
#' within-cohort / between-cohort two-way fusion built by
#' \code{genInvTwoWayFusionTransformMat()}.
#'
#' With treatment effects ordered by cohort --- cohort \eqn{g_k} occupies
#' \code{first_inds[k]:(first_inds[k + 1] - 1)}, of size \eqn{n_k = T - g_k + 1}
#' --- the inverse is block lower-triangular: its first column-block is the
#' first \eqn{n_k} rows of the all-ones lower-triangular matrix (the "spine" of
#' the earliest cohort \eqn{g_1}); its strictly-lower off-diagonal blocks are
#' same-event-time selectors \eqn{S(g_j, g_k) = [\boldsymbol I_{n_k}\ \boldsymbol
#' 0]}; and its diagonal blocks are \eqn{\boldsymbol I_{n_k}} for \eqn{k \ge 2}
#' (or the all-ones lower-triangular spine for \eqn{k = 1}).
#'
#' @param n_vars Integer; the number of treatment effects \eqn{\mathfrak W}.
#' @param first_inds Integer vector of length \code{G}; the index, within the
#'   treatment-effect block, of each cohort's first treatment effect.
#' @param G Integer; the number of treated cohorts.
#' @return The \code{n_vars x n_vars} matrix \eqn{(D^{(2)}_{ES})^{-1}}.
#' @keywords internal
#' @noRd
genInvEventStudyFusionTransformMat <- function(n_vars, first_inds, G) {
	stopifnot(length(n_vars) == 1, n_vars >= 0)
	stopifnot(is.numeric(G), length(G) == 1, G >= 0)
	if (G > 0) {
		stopifnot(is.numeric(first_inds), length(first_inds) == G)
		if (n_vars > 0) {
			stopifnot(first_inds[1] == 1)
			if (G > 1) {
				stopifnot(all(diff(first_inds) > 0))
			}
			stopifnot(first_inds[G] <= n_vars)
		} else {
			stopifnot(G == 0)
		}
	} else {
		stopifnot(length(first_inds) == 0, n_vars == 0)
	}

	D_inv <- matrix(0, nrow = n_vars, ncol = n_vars)
	if (n_vars == 0) {
		return(D_inv)
	}

	# Cohort block boundaries and sizes n_k = T - g_k + 1.
	block_starts <- first_inds
	block_ends <- c(first_inds[-1] - 1L, n_vars)
	n_k <- block_ends - block_starts + 1L
	n1 <- n_k[1]
	cols1 <- block_starts[1]:block_ends[1]

	# (tilde D^{(1)}(1)^{-1})^T is the n1 x n1 all-ones lower-triangular matrix.
	LT1 <- matrix(0, n1, n1)
	LT1[lower.tri(LT1, diag = TRUE)] <- 1

	for (k in 1:G) {
		rows_k <- block_starts[k]:block_ends[k]
		# Block (k, 1): first n_k rows of LT1, at the earliest cohort's columns.
		# For k = 1 this is the full spine block (the only directly penalized
		# base term plus its adjacent-event-time differences).
		D_inv[rows_k, cols1] <- LT1[seq_len(n_k[k]), , drop = FALSE]
		if (k >= 2) {
			# Strictly-lower off-diagonal same-event-time selectors
			# S(g_j, g_k) = [I_{n_k} | 0].
			if (k >= 3) {
				for (j in 2:(k - 1)) {
					cols_j <- block_starts[j]:block_ends[j]
					D_inv[rows_k, cols_j[seq_len(n_k[k])]] <- diag(n_k[k])
				}
			}
			# Diagonal block I_{n_k}.
			D_inv[rows_k, rows_k] <- diag(n_k[k])
		}
	}

	D_inv
}


#' @title Dispatch the inverse treatment-effect fusion block by structure
#' @description Single dispatch choke point returning the inverse treatment-effect
#'   fusion block for `fusion_structure` (`"cohort"` via
#'   `genInvTwoWayFusionTransformMat()`, or `"event_study"` via
#'   `genInvEventStudyFusionTransformMat()`), or returning `d_inv_treat` verbatim
#'   when non-`NULL` (overriding `fusion_structure` across all consumers).
#' @param num_treats,first_inds,G As in `genInvTwoWayFusionTransformMat()`.
#' @param fusion_structure One of `"cohort"` or `"event_study"`.
#' @param d_inv_treat Optional `num_treats x num_treats` already-inverted
#'   user treatment-effect block (`solve(fusion_matrix)`). Default `NULL`.
#' @return The `num_treats x num_treats` inverse treatment-effect fusion block.
#' @keywords internal
#' @noRd
.gen_inv_treat_block <- function(
	num_treats,
	first_inds,
	G,
	fusion_structure = "cohort",
	d_inv_treat = NULL
) {
	if (!is.null(d_inv_treat)) {
		stopifnot(identical(
			dim(d_inv_treat),
			c(as.integer(num_treats), as.integer(num_treats))
		))
		return(d_inv_treat)
	}
	if (identical(fusion_structure, "event_study")) {
		genInvEventStudyFusionTransformMat(num_treats, first_inds, G)
	} else {
		genInvTwoWayFusionTransformMat(num_treats, first_inds, G)
	}
}


#' @title Validate a user-supplied `fusion_matrix` and return its inverse block
#' @description Validates `fusion_matrix` for `fetwfe()` and returns
#'   `solve(fusion_matrix)` (or `NULL` when `fusion_matrix` is `NULL`).
#' @param fusion_matrix User-supplied forward difference matrix `D_N`, or `NULL`.
#' @param num_treats,G,T Integers; required dimension and panel counts for errors.
#' @param fusion_structure_supplied Logical; gates the override notice message.
#' @param verbose Logical; gates the override notice `message()`.
#' @return `NULL` or the `num_treats x num_treats` matrix `solve(fusion_matrix)`.
#' @keywords internal
#' @noRd
.validate_fusion_matrix <- function(
	fusion_matrix,
	num_treats,
	G,
	T,
	fusion_structure_supplied = FALSE,
	verbose = FALSE
) {
	if (is.null(fusion_matrix)) {
		return(NULL)
	}

	# --- type / shape ----------------------------------------------------
	if (
		!is.matrix(fusion_matrix) ||
			!is.numeric(fusion_matrix) ||
			!all(is.finite(fusion_matrix))
	) {
		stop(
			"fusion_matrix must be a finite numeric matrix (it is the ",
			"num_treats x num_treats forward-differences matrix D_N). Got an ",
			"object of class ",
			paste(class(fusion_matrix), collapse = "/"),
			if (is.matrix(fusion_matrix) && !all(is.finite(fusion_matrix))) {
				" containing non-finite (NA/NaN/Inf) entries."
			} else {
				"."
			},
			call. = FALSE
		)
	}
	if (
		nrow(fusion_matrix) != num_treats || ncol(fusion_matrix) != num_treats
	) {
		stop(
			"fusion_matrix must be a num_treats x num_treats numeric matrix; ",
			"got ",
			nrow(fusion_matrix),
			" x ",
			ncol(fusion_matrix),
			", expected num_treats = ",
			num_treats,
			" for this panel (G = ",
			G,
			" treated cohorts, T = ",
			T,
			" periods): one per treated cohort per period from its first ",
			"treated period. Rows and columns follow the cohort-major (g, t) ",
			"order: cohorts in adoption order, each cohort's effects in ",
			"event-time order.",
			call. = FALSE
		)
	}

	# --- invertibility ---------------------------------------------------
	d_inv_treat <- tryCatch(
		solve(fusion_matrix),
		error = function(e) {
			stop(
				"fusion_matrix is singular (or numerically non-invertible) and ",
				"cannot be inverted: ",
				conditionMessage(e),
				". It must be an invertible forward-differences matrix D_N.",
				call. = FALSE
			)
		}
	)

	# Under fixed-dimension scoping, any finite invertible D_N satisfies
	# Assumption (D), so warn rather than error when near-singular (`solve()`
	# may be unreliable): 1e-10 sits well above R's computational singularity
	# floor and far below any legitimate D_N (built-in rcond ~ 1/(T*sqrt(2*T))).
	rcond_floor <- 1e-10
	rc <- rcond(fusion_matrix)
	if (is.finite(rc) && rc < rcond_floor) {
		warning(
			"fusion_matrix is numerically near-singular (reciprocal condition ",
			"number = ",
			format(rc, digits = 6),
			" < ",
			format(rcond_floor, digits = 6),
			"). It is still invertible and yields a valid point estimator, but ",
			"solve(fusion_matrix) may be numerically unreliable; consider a ",
			"better-conditioned D_N.",
			call. = FALSE
		)
	}

	# --- override notice -------------------------------------------------
	if (isTRUE(fusion_structure_supplied) && isTRUE(verbose)) {
		message(
			"fusion_matrix was supplied, so it overrides fusion_structure for ",
			"the treatment-effect block."
		)
	}

	d_inv_treat
}


#' Build the **entire** inverse-fusion matrix \(D_N^{-1}\)
#'
#' Constructs the `p x p` block-diagonal matrix \(\boldsymbol D_N^{-1}\) (same
#' 7-block layout as `transformXintImproved()`).
#'
#' @param first_inds Integer vector (length \code{G}).
#'   `first_inds[g]` is the 1-based column index of the first base
#'   treatment-effect parameter \(\tau_{g,0}\) for cohort \code{g}.
#' @param T,G,d,num_treats,fusion_structure,d_inv_treat As in
#'   `transformXintImproved()`.
#'
#' @return Dense `p x p` base-R numeric matrix.
#'
#' @keywords internal
#' @noRd
genFullInvFusionTransformMat <- function(
	first_inds,
	T,
	G,
	d,
	num_treats,
	fusion_structure = "cohort",
	d_inv_treat = NULL
) {
	stopifnot(is.numeric(G), length(G) == 1L, G >= 1L)
	stopifnot(is.numeric(T), length(T) == 1L, T >= 2L, G <= T - 1)
	stopifnot(is.numeric(d), length(d) == 1L, d >= 0L)
	stopifnot(length(first_inds) == G)

	block1 <- genBackwardsInvFusionTransformMat(G)
	block2 <- genBackwardsInvFusionTransformMat(T - 1)
	block3 <- if (d > 0) diag(d) else NULL
	block4 <- if (d > 0) {
		kronecker(genBackwardsInvFusionTransformMat(G), diag(d))
	} else {
		NULL
	}
	block5 <- if (d > 0) {
		kronecker(genBackwardsInvFusionTransformMat(T - 1), diag(d))
	} else {
		NULL
	}
	block6 <- .gen_inv_treat_block(
		num_treats = num_treats,
		first_inds = first_inds,
		G = G,
		fusion_structure = fusion_structure,
		d_inv_treat = d_inv_treat
	)
	block7 <- if (d > 0) {
		kronecker(
			.gen_inv_treat_block(
				num_treats = num_treats,
				first_inds = first_inds,
				G = G,
				fusion_structure = fusion_structure,
				d_inv_treat = d_inv_treat
			),
			diag(d)
		)
	} else {
		NULL
	}

	blocks <- list(block1, block2, block3, block4, block5, block6, block7)
	blocks <- Filter(Negate(is.null), blocks)

	# Convert Matrix::bdiag()'s sparse dgCMatrix to dense because downstream
	# ridge-row augmentation uses rbind() on dense matrices.
	full_D_inv <- as.matrix(Matrix::bdiag(blocks))

	p <- getP(G = G, T = T, d = d, num_treats = num_treats)
	stopifnot(nrow(full_D_inv) == p, ncol(full_D_inv) == p)

	return(full_D_inv)
}
