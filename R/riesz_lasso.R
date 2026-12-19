# High-dimensional (p >= NT) nodewise solver, penalty selection, and diagnostics.
# Replaces the fixed-p ridged inverse `v = (Sigma_hat + tiny*I)^{-1} a` (invalid
# once p >= NT) with the nodewise Riesz representer below.

#' Nodewise (desparsified) debiasing direction for the high-dimensional regime
#'
#' @description
#' Solves `v_hat = argmin_v (1/2) v' Sig v - a' v + lambda * ||v||_1` by
#' coordinate descent. By the KKT conditions the minimizer satisfies
#' `|| Sig %*% v_hat - a ||_inf <= lambda` (the relaxed-inverse feasibility used
#' in the high-dimensional FETWFE remainder bound) and reduces to `Sig^{-1} a`
#' as `lambda -> 0` when `Sig` is nonsingular. `O(p^2)` per sweep via rank-1
#' updates of `Sig %*% v`.
#'
#' @param Sig Numeric matrix; the (whitened theta-space) Gram `X'X / n`.
#' @param a Numeric vector; the target direction (length `ncol(Sig)`).
#' @param lambda Numeric scalar; the nodewise l1 penalty.
#' @param max_iter Integer; maximum coordinate-descent sweeps.
#' @param tol Numeric; convergence tolerance on the max coordinate change.
#' @return `v` with attributes `feasibility` (`= ||Sig v - a||_inf`), `iters`,
#'   and `converged` (`FALSE` => `lambda` likely too small / more iterations
#'   needed).
#' @keywords internal
#' @noRd
riesz_lasso <- function(Sig, a, lambda, max_iter = 5000L, tol = 1e-9) {
	p <- length(a)
	v <- numeric(p)
	Sv <- numeric(p) # Sig %*% v, maintained incrementally
	dgSig <- diag(Sig)
	it <- 0L
	converged <- FALSE
	for (it in seq_len(max_iter)) {
		max_change <- 0
		for (j in seq_len(p)) {
			if (dgSig[j] <= 0) {
				# Non-positive diagonal: leave v_j = 0; its |a_j| residual still enters feasibility.
				next
			}
			cj <- Sv[j] - dgSig[j] * v[j]
			rho <- a[j] - cj
			vj_new <- sign(rho) * max(0, abs(rho) - lambda) / dgSig[j]
			dv <- vj_new - v[j]
			if (dv != 0) {
				Sv <- Sv + Sig[, j] * dv
				v[j] <- vj_new
				adv <- abs(dv)
				if (adv > max_change) {
					max_change <- adv
				}
			}
		}
		if (max_change < tol) {
			converged <- TRUE
			break
		}
	}
	# Take the max over all p coordinates, including skipped zero-diagonal
	# columns: a zero Gram column with nonzero a_j means no Riesz representer
	# exists in that coordinate, so feasibility must reflect |a_j| (#325).
	attr(v, "feasibility") <- max(abs(Sv - a))
	attr(v, "iters") <- it
	attr(v, "converged") <- converged
	v
}

#' Theory-scaled nodewise penalty `lambda_node = c * scale * sqrt(log p / N)`
#'
#' @description The high-dimensional FETWFE theory rate scale. The effective
#'   sample size is the number of clusters `N` (units), not `n = NT`. `scale`
#'   rescales to the units of the constraint `||Sig v - a||_inf` (the accessor
#'   passes `scale = max(abs(a))`).
#' @keywords internal
#' @noRd
lambda_node_default <- function(p, N, const = 1.0, scale = 1.0) {
	const * scale * sqrt(log(p) / N)
}

#' @title Solve one high-dimensional nodewise (desparsified-lasso) direction
#' @description Shared desparsification primitive for `debiasedATT()`,
#'   `.build_regression_if_highdim()`, and `.build_debiased_treat_cells_highdim()`
#'   so the point estimate and both band channels solve the identical direction
#'   for the relaxed-inverse constraint `||Sig v - a||_inf <= lambda_node` of
#'   paper eq. `debiased.highdim.v` (Theorems `debiased.highdim.thm` and
#'   `debiased.highdim.joint.thm`).
#'
#'   **Lockstep contract:** `.cv_lambda_node()` scales its search anchor by
#'   `scale = max(abs(a))`; changing `scale` here requires changing it there so
#'   the CV's selected `lambda_c` stays transferable to the solve deployed here.
#' @param Sig Numeric `p x p`; uncentered Gram `crossprod(X) / n`.
#' @param a Numeric length `p`; target theta-space loading.
#' @param p,N Numeric; dimension and cluster count (`n / T`) for `lambda_node_default()`.
#' @param lambda_c Numeric; leading penalty constant.
#' @param max_iter,tol `riesz_lasso()` coordinate-descent controls.
#' @return A list with `v`, `lambda_node`, `feasibility` (`||Sig v - a||_inf`),
#'   and `converged`.
#' @keywords internal
#' @noRd
.solve_nodewise <- function(Sig, a, p, N, lambda_c, max_iter, tol) {
	stopifnot(length(a) == p, ncol(Sig) == p)
	lambda_node <- lambda_node_default(
		p = p,
		N = N,
		const = lambda_c,
		scale = max(abs(a))
	)
	v <- riesz_lasso(
		Sig,
		a,
		lambda_node,
		max_iter = max_iter,
		tol = tol
	)
	list(
		v = v,
		lambda_node = lambda_node,
		feasibility = attr(v, "feasibility"),
		converged = attr(v, "converged")
	)
}

# Relative tolerance for the KKT feasibility certificate. Because the L1 optimum
# binds ||Sig v - a||_inf = lambda_node, coordinate-descent round-off overshoots
# slightly (~1e-9..1e-8). This slack sits above solver round-off and is
# deliberately decoupled from `riesz_tol`, separating round-off from genuine
# constraint violations.
.RIESZ_FEASIBILITY_RTOL <- 1e-6

#' @title KKT feasibility test for a high-dim nodewise direction
#' @description `TRUE` iff the relaxed-inverse certificate holds to within the
#'   feasibility tolerance: `feasibility <= lambda_node * (1 + rtol)`. Vectorized.
#'   The single source for every nodewise feasibility check -- the `debiasedATT()`
#'   / `simultaneousCIs()` warnings, the `lambda_c = "cv"` grid gate, and the
#'   high-dim print diagnostics -- so they always agree. See `.RIESZ_FEASIBILITY_RTOL`.
#' @param feasibility Numeric (scalar or vector); `||Sig v - a||_inf`.
#' @param lambda_node Numeric (scalar or vector); the nodewise penalty scale.
#' @param rtol Relative feasibility tolerance; defaults to `.RIESZ_FEASIBILITY_RTOL`.
#' @return Logical of the recycled length of `feasibility` / `lambda_node`.
#' @keywords internal
#' @noRd
.riesz_feasible <- function(
	feasibility,
	lambda_node,
	rtol = .RIESZ_FEASIBILITY_RTOL
) {
	feasibility <= lambda_node * (1 + rtol)
}

#' Elapsed seconds for `.cv_lambda_node()`'s `cv_time_budget`
#'
#' @return The `"elapsed"` entry of `proc.time()`, in seconds.
#' @keywords internal
#' @noRd
.cv_elapsed <- function() {
	proc.time()[["elapsed"]]
}

#' Cross-validate the high-dimensional nodewise penalty constant `lambda_c`
#'
#' @description
#' Selects `lambda_c` in `lambda_node = lambda_c * max(|a|) * sqrt(log p / N)`
#' by unit-level CV of the Riesz loss `L(v) = 0.5 v' Sig v - a' v`, restricted
#' to KKT-feasible grid points (falls back to `lambda_c = 1.0` if none qualify).
#' Because `max(|a|)` and `sqrt(log p / N)` are factored out via
#' `lambda_node_default()`, one selected `lambda_c` transfers across effect
#' directions (point estimate and simultaneous bands). Fold assignment is
#' seeded from `N * T` under `.with_preserved_rng()`, so CV is reproducible at
#' the `debiasedATT()` and `simultaneousCIs()` call sites given the same `Sig`,
#' `X`, `N`, `T`, and direction (and `cv_time_budget = Inf`).
#'
#' @param Sig_full Numeric `p x p`; full-data Gram `crossprod(X) / n`.
#' @param a Numeric length `p`; target theta-space direction.
#' @param X Numeric `n x p` (`n = N*T`); unit-major balanced design.
#' @param N_units,T Integer; units and time periods.
#' @param mult_grid Numeric; multipliers of the theory scale to search.
#' @param nfolds Integer; CV folds over units.
#' @param riesz_max_iter,riesz_tol Nodewise-solver controls.
#' @param gate_max_iter Integer; iteration cap for the full-data feasibility
#'   gate (capped at `riesz_max_iter`).
#' @param cv_fold_max_iter Integer or `NULL`; iteration cap for CV fold solves
#'   (`NULL` -> `min(riesz_max_iter, 5000L)`). Non-converging fold solves bail
#'   their grid point.
#' @param cv_time_budget Numeric; wall-clock budget in seconds (`Inf` = off,
#'   fully deterministic). On timeout, falls back to `lambda_c = 1.0` with a
#'   warning.
#' @return A list with `lambda_c`, `fallback`, `fallback_reason`
#'   (`"infeasible"`, `"all_bailed"`, `"time"`, or `NA`), `cv_loss`, `feasible`,
#'   `bailed`, and `mult_grid`.
#' @keywords internal
#' @noRd
.cv_lambda_node <- function(
	Sig_full,
	a,
	X,
	N_units,
	T,
	mult_grid = c(0.15, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0),
	nfolds = 5L,
	riesz_max_iter = 5000L,
	riesz_tol = 1e-9,
	gate_max_iter = 500L,
	cv_fold_max_iter = NULL,
	cv_time_budget = Inf
) {
	p <- length(a)
	# Cap fold solves at 5000 sweeps even when riesz_max_iter is raised: folds
	# only rank grid points while the deployed solve keeps the full budget.
	if (is.null(cv_fold_max_iter)) {
		cv_fold_max_iter <- min(as.integer(riesz_max_iter), 5000L)
	}
	lam0 <- lambda_node_default(
		p = p,
		N = N_units,
		const = 1.0,
		scale = max(abs(a))
	)
	gate_iter <- min(gate_max_iter, riesz_max_iter)

	# Full-data feasibility gate: requires both convergence within gate_iter
	# and KKT feasibility, conservatively biasing CV toward larger constants
	# relative to the deployed solve's full riesz_max_iter budget.
	lambdas <- mult_grid * lam0
	feasible <- vapply(
		lambdas,
		function(lam) {
			vf <- riesz_lasso(
				Sig_full,
				a,
				lam,
				max_iter = gate_iter,
				tol = riesz_tol
			)
			isTRUE(attr(vf, "converged")) &&
				.riesz_feasible(attr(vf, "feasibility"), lam)
		},
		logical(1)
	)
	feas_idx <- which(feasible)

	bailed <- rep(FALSE, length(mult_grid))
	.fallback <- function(reason) {
		list(
			lambda_c = 1.0,
			fallback = TRUE,
			fallback_reason = reason,
			cv_loss = rep(NA_real_, length(mult_grid)),
			feasible = feasible,
			bailed = bailed,
			mult_grid = mult_grid
		)
	}
	if (length(feas_idx) == 0L) {
		return(.fallback("infeasible"))
	}

	# Unit-major balanced panel: unit i occupies rows ((i-1)*T + 1):(i*T).
	# Order units from X alone since the Riesz loss does not involve y.
	cv_seed <- as.integer(min(as.numeric(N_units) * T, .Machine$integer.max))
	ord <- .cv_unit_order(X, N_units, T)
	fold <- .with_preserved_rng(
		cv_seed,
		.cv_unit_folds(N_units, nfolds, ord)
	)
	unit_of_row <- rep(seq_len(N_units), each = T)
	# Loop fold-outer / grid-inner so each fold's train/test Gram is built once
	# while only one fold's two p x p Grams stay live in memory.
	loss_sum <- rep(0, length(mult_grid))
	t0 <- .cv_elapsed()
	timed_out <- FALSE
	over_budget <- function() {
		is.finite(cv_time_budget) &&
			(.cv_elapsed() - t0) > cv_time_budget
	}
	for (f in seq_len(nfolds)) {
		if (over_budget()) {
			timed_out <- TRUE
			break
		}
		test_rows <- unit_of_row %in% which(fold == f)
		X_tr <- X[!test_rows, , drop = FALSE]
		X_te <- X[test_rows, , drop = FALSE]
		Sig_tr <- crossprod(X_tr) / nrow(X_tr)
		Sig_te <- crossprod(X_te) / nrow(X_te)
		for (gi in feas_idx) {
			if (bailed[gi]) {
				next
			}
			if (over_budget()) {
				timed_out <- TRUE
				break
			}
			v_tr <- riesz_lasso(
				Sig_tr,
				a,
				lambdas[gi],
				max_iter = cv_fold_max_iter,
				tol = riesz_tol
			)
			if (!isTRUE(attr(v_tr, "converged"))) {
				# Exclude unconverged grid points (and skip remaining folds)
				# rather than letting an unconverged direction win the argmin.
				bailed[gi] <- TRUE
				next
			}
			# Held-out Riesz loss 0.5 v' Sig_te v - a' v, summed across folds.
			loss_sum[gi] <- loss_sum[gi] +
				0.5 * as.numeric(crossprod(v_tr, Sig_te %*% v_tr)) -
				sum(a * v_tr)
		}
		if (timed_out) {
			break
		}
	}

	# Score only grid points that converged in every fold; an incomplete sweep
	# on timeout falls back to lambda_c = 1.0.
	cv_loss <- rep(NA_real_, length(mult_grid))
	if (timed_out) {
		warning(
			"The lambda_c cross-validation reached `cv_time_budget` (",
			signif(cv_time_budget, 3),
			"s) and stopped early; fell back to the theory scale (lambda_c = 1.0).",
			call. = FALSE
		)
		return(.fallback("time"))
	}
	fully_scored <- feas_idx[!bailed[feas_idx]]
	cv_loss[fully_scored] <- loss_sum[fully_scored] / nfolds
	if (length(fully_scored) == 0L) {
		return(.fallback("all_bailed"))
	}
	best <- fully_scored[which.min(cv_loss[fully_scored])]
	list(
		lambda_c = mult_grid[best],
		fallback = FALSE,
		fallback_reason = NA_character_,
		cv_loss = cv_loss,
		feasible = feasible,
		bailed = bailed,
		mult_grid = mult_grid
	)
}

#' @title Resolve high-dimensional nodewise penalty constant `lambda_c`
#' @description Runs `.cv_lambda_node()` when `lambda_c` is `"cv"` and
#'   otherwise returns the fixed numeric `lambda_c` unchanged. Shared by
#'   `.debiased_att_highdim_direction()` and
#'   `.simultaneous_bootstrap_regression_highdim()`.
#' @inheritParams .cv_lambda_node
#' @param Sig Numeric `p x p`; full-data Gram `crossprod(X) / n`.
#' @param a_att Numeric length `p`; overall-ATT theta-space direction.
#' @param N Integer; number of units (`n / T`).
#' @param lambda_c Positive numeric scalar or `"cv"`.
#' @return A list with `lambda_c_used` (numeric scalar) and `lambda_cv`
#'   (`.cv_lambda_node()`'s return when `lambda_c` is `"cv"`, else `NULL`).
#' @keywords internal
#' @noRd
.resolve_highdim_lambda_c <- function(
	Sig,
	a_att,
	X,
	N,
	T,
	lambda_c,
	riesz_max_iter,
	riesz_tol,
	cv_time_budget
) {
	lambda_cv <- NULL
	lambda_c_used <- lambda_c
	if (identical(lambda_c, "cv")) {
		lambda_cv <- .cv_lambda_node(
			Sig,
			a_att,
			X,
			N,
			T,
			riesz_max_iter = riesz_max_iter,
			riesz_tol = riesz_tol,
			cv_time_budget = cv_time_budget
		)
		lambda_c_used <- lambda_cv$lambda_c
	}
	list(lambda_c_used = lambda_c_used, lambda_cv = lambda_cv)
}

#' @title Validate high-dimensional nodewise-solver arguments
#' @description Shared validator for the high-dimensional nodewise-solver
#'   controls of [simultaneousCIs()] and [debiasedATT()].
#' @inheritParams simultaneousCIs
#' @param fn_name Character scalar; bare calling function name (without `"()"`)
#'   for error message prefixes.
#' @return `riesz_max_iter` coerced to integer.
#' @keywords internal
#' @noRd
.validate_highdim_nodewise_args <- function(
	lambda_c,
	riesz_max_iter,
	riesz_tol,
	cv_time_budget,
	fn_name
) {
	# Validated unconditionally even when unused (e.g., p < NT, or
	# method = "analytic" in simultaneousCIs()) so malformed controls fail loudly
	# at call time.
	if (
		!(identical(lambda_c, "cv") ||
			(is.numeric(lambda_c) &&
				length(lambda_c) == 1L &&
				is.finite(lambda_c) &&
				lambda_c > 0))
	) {
		stop(
			sprintf(
				"%s(): `lambda_c` must be a single finite positive number or \"cv\".",
				fn_name
			),
			call. = FALSE
		)
	}
	if (
		!is.numeric(riesz_max_iter) ||
			length(riesz_max_iter) != 1L ||
			is.na(riesz_max_iter) ||
			riesz_max_iter < 1 ||
			riesz_max_iter != round(riesz_max_iter)
	) {
		stop(
			sprintf(
				"%s(): `riesz_max_iter` must be a single positive integer.",
				fn_name
			),
			call. = FALSE
		)
	}
	# `Inf` passes `Inf != round(Inf)` above and is caught here alongside values
	# exceeding `.Machine$integer.max`.
	if (.exceeds_integer_max(riesz_max_iter)) {
		stop(
			sprintf(
				"%s(): `riesz_max_iter` %s.",
				fn_name,
				.format_int_max_range(riesz_max_iter)
			),
			call. = FALSE
		)
	}
	if (
		!is.numeric(riesz_tol) ||
			length(riesz_tol) != 1L ||
			!is.finite(riesz_tol) ||
			riesz_tol <= 0
	) {
		stop(
			sprintf(
				"%s(): `riesz_tol` must be a single finite positive number.",
				fn_name
			),
			call. = FALSE
		)
	}
	if (
		!is.numeric(cv_time_budget) ||
			length(cv_time_budget) != 1L ||
			is.na(cv_time_budget) ||
			cv_time_budget <= 0
	) {
		stop(
			sprintf(
				"%s(): `cv_time_budget` must be a single positive number (seconds) or `Inf`.",
				fn_name
			),
			call. = FALSE
		)
	}
	as.integer(riesz_max_iter)
}

#' @title Attach high-dimensional nodewise diagnostics to a result list
#' @description Appends the high-dimensional nodewise diagnostics
#'   (`feasibility`, `converged`, `lambda_node`, `lambda_c`,
#'   `lambda_c_selection`), optional six-field `lambda_cv` subset, and optional
#'   per-cell propensity diagnostics (`propensity_feasibility`,
#'   `propensity_converged`, `propensity_lambda_node`) in that order. Shared by
#'   `debiasedATT()` and `.attach_simultaneous_bootstrap_diagnostics()`.
#' @param out Named list to append diagnostics to.
#' @param feasibility,converged,lambda_node Nodewise diagnostics (scalars for
#'   `debiasedATT()`, per-effect vectors for `simultaneousCIs()`).
#' @param lambda_c Requested node-penalty constant (positive numeric or `"cv"`).
#' @param lambda_c_used Resolved numeric node-penalty constant.
#' @param lambda_cv `.cv_lambda_node()` return list, or `NULL`.
#' @param cell_diag Per-cell propensity diagnostics list (`feasibility`,
#'   `converged`, `lambda_node`), or `NULL`.
#' @return `out` with the high-dimensional diagnostic fields appended.
#' @keywords internal
#' @noRd
.attach_highdim_diagnostics <- function(
	out,
	feasibility,
	converged,
	lambda_node,
	lambda_c,
	lambda_c_used,
	lambda_cv = NULL,
	cell_diag = NULL
) {
	out$feasibility <- feasibility
	out$converged <- converged
	out$lambda_node <- lambda_node
	out$lambda_c <- lambda_c_used
	out$lambda_c_selection <- if (identical(lambda_c, "cv")) {
		"cv"
	} else {
		"fixed"
	}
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
	if (!is.null(cell_diag)) {
		out$propensity_feasibility <- cell_diag$feasibility
		out$propensity_converged <- cell_diag$converged
		out$propensity_lambda_node <- cell_diag$lambda_node
	}
	out
}
