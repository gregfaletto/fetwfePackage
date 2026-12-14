# High-dimensional (p >= NT) debiasing direction for debiasedATT() (#31).
#
# The fixed-p debiased path builds the debiasing direction as the exact/ridged
# inverse v = (Sigma_hat + tiny*I)^{-1} a, which is invalid once p >= NT. In the
# high-dimensional regime v is instead the nodewise (desparsified) Riesz
# representer of the high-dimensional FETWFE theory, computed as the
# l1-penalized solve below. Ported verbatim from the validated reference
# `simulations/highdim_functions.R::riesz_lasso` in the FETWFE paper repo.

#' Nodewise (desparsified) debiasing direction for the high-dimensional regime
#'
#' @description
#' Solves `v_hat = argmin_v (1/2) v' Sig v - a' v + lambda * ||v||_1` by
#' coordinate descent. By the KKT conditions the minimizer satisfies
#' `|| Sig %*% v_hat - a ||_inf <= lambda` --- the relaxed-inverse feasibility the
#' high-dimensional FETWFE theory remainder bound uses --- and as `lambda -> 0`
#' with `Sig` nonsingular it returns the exact inverse `Sig^{-1} a` (the fixed-p
#' boundary). `O(p^2)` per sweep via a rank-1 maintenance of `Sig %*% v`.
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
				# All-zero (or non-positive-diagonal) Gram column: leave v_j = 0.
				# Its residual |Sv - a|_j = |a_j| still enters `feasibility` below --
				# see the note there; this is intentional, not an oversight.
				next
			}
			cj <- Sv[j] - dgSig[j] * v[j] # (Sig v)_j without the j-th term
			rho <- a[j] - cj
			vj_new <- sign(rho) * max(0, abs(rho) - lambda) / dgSig[j] # soft-threshold
			dv <- vj_new - v[j]
			if (dv != 0) {
				Sv <- Sv + Sig[, j] * dv # rank-1 update of Sig %*% v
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
	# Feasibility certificate ||Sig v - a||_inf, the KKT residual. Semantics note
	# (#325): the max is taken over ALL p coordinates, INCLUDING any skipped
	# zero-diagonal columns (whose residual is the full |a_j|). This is deliberate:
	# a zero Gram column with a nonzero target means the Riesz representer genuinely
	# does not exist in that coordinate, so the constraint truly cannot be met and
	# reporting infeasibility is correct. Do NOT "fix" this by restricting the max
	# to active (`dgSig > 0`) coordinates -- that would mask a real infeasibility and
	# let an undefined direction pass the gate. Unreachable from the real pipeline
	# (the full design's `min(diag(Sig))` is bounded well above 0), so this guards a
	# theoretical corner, not an observed one.
	attr(v, "feasibility") <- max(abs(Sv - a)) # ||Sig v - a||_inf
	attr(v, "iters") <- it
	attr(v, "converged") <- converged # FALSE => lambda likely too small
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
#' @description The single desparsification primitive shared by `debiasedATT()`
#'   and the two high-dim bootstrap channels (`.build_regression_if_highdim()`
#'   and `.build_debiased_treat_cells_highdim()`): scale the theory penalty by
#'   `max(abs(a))`, solve the L1-penalized Riesz representer, and read back the
#'   KKT `feasibility` / `converged` diagnostics. Coverage validity relies on
#'   the point estimate and both band channels
#'   solving the IDENTICAL direction, so this contract is single-sourced here
#'   (the callers diverge only on what they do with `v`). Theory: the relaxed-inverse
#'   constraint `||Sig v - a||_inf <= lambda_node` this solves is eq.
#'   `debiased.highdim.v`, cited by Theorem `debiased.highdim.thm` (uniformly valid
#'   debiased ATT); Theorem `debiased.highdim.joint.thm`
#'   (simultaneous bands) derives its per-functional representation from that one,
#'   which is why the same primitive serves the point estimate and both bands. (#366)
#'
#'   **Lockstep partner:** `.cv_lambda_node()` searches `mult_grid * lam0` with
#'   `lam0 = lambda_node_default(..., scale = max(abs(a)))`. Its selected
#'   `lambda_c` is only transferable to the solve deployed here because BOTH use
#'   `scale = max(abs(a))` -- that is the (#295, Decision D2) "one `lambda_c` for
#'   the point estimate AND the band" claim. Change the scaling here and the CV
#'   anchor drifts; change it in both or neither. Both sides are pinned: this one
#'   by the `.solve_nodewise()` contract test in `test-debiased-att-highdim.R`,
#'   `.cv_lambda_node()`'s by the anchor test in `test-cv-lambda-node-295.R`.
#' @param Sig Numeric `p x p`; the (singular, uncentered) Gram `crossprod(X) / n`.
#' @param a Numeric length `p`; the target loading (theta-space direction).
#' @param p,N Numeric; passed to `lambda_node_default()` (`N` = clusters = n / T).
#'   `N` arrives as a double from `debiasedATT()` and as an integer from the two
#'   band channels; `sqrt(log(p) / N)` is unaffected either way.
#'   `p` is redundant with `length(a)` at every call site and is asserted against
#'   it below: an inconsistent `p` would otherwise yield a silently wrong penalty,
#'   which is the exact failure this consolidation exists to make impossible.
#' @param lambda_c Numeric; the leading penalty constant.
#' @param max_iter,tol `riesz_lasso()` coordinate-descent controls.
#' @return A list with `v` (the direction), `lambda_node` (the penalty used),
#'   `feasibility` (`||Sig v - a||_inf`), and `converged`.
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

# Relative tolerance for the high-dim nodewise KKT feasibility certificate. The
# desparsified L1 direction BINDS its constraint by construction
# (||Sig v - a||_inf = lambda_node at the L1 optimum), so a converged solver
# overshoots only by coordinate-descent round-off (~1e-9..1e-8 relative). The
# feasibility slack must therefore floor ABOVE solver precision -- it is
# deliberately DECOUPLED from the convergence control `riesz_tol`, which
# previously doubled as the slack at 1e-9 (below precision), spuriously flagging
# legitimately-binding directions as infeasible (gregfaletto/fetwfe#88). A
# genuine infeasibility (lambda_c too small / non-convergence) overshoots by
# >> 1e-6, so 1e-6 cleanly separates round-off from a real constraint violation.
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
#' Selects the leading constant `lambda_c` of the nodewise penalty
#' `lambda_node = lambda_c * max(|a|) * sqrt(log p / N)` **per fit** by
#' cross-validating the unit-level Riesz loss `L(v) = 0.5 v' Sig v - a' v`,
#' restricted to the **KKT-feasible region** (the grid points where
#' `riesz_lasso()` converges and `||Sig v - a||_inf <= lambda_node`). This is the
#' desparsified-lasso / auto-DML penalty-selection standard (van de Geer; hdi;
#' Chernozhukov-Newey-Singh), replacing the fixed theory-scale `lambda_c = 1.0`
#' (#295, Decision D2). The theory scale `1.0` is the documented **fallback** when
#' no grid point is feasible.
#'
#' The constant is in pure-constant units (the `max(|a|)` constraint scale and the
#' `sqrt(log p / N)` rate are factored out by `lambda_node_default()`), so the
#' same selected constant transfers across effect directions -- the D2 "one
#' `lambda_c` for the point estimate AND the simultaneous band" requirement
#' (`debiasedATT()` CV-selects on the overall-ATT direction; the band reuses the
#' constant, scaling each effect's `lambda_node_k` by its own `max(|a_k|)`).
#'
#' **Determinism.** The only RNG draw is the unit-fold assignment, seeded from the
#' data (`as.integer(N * T)`, the `.fit_q1_nuisance()` convention) under
#' `.with_preserved_rng()`; `riesz_lasso()` is itself deterministic. So the CV is
#' reproducible at the `debiasedATT()` and `simultaneousCIs()` call
#' sites (same `Sig` / `X` / `N` / `T` / direction).
#'
#' @param Sig_full Numeric `p x p`; the full-data Gram `crossprod(X) / n`.
#' @param a Numeric length `p`; the target (theta-space) direction.
#' @param X Numeric `n x p` (`n = N*T`); the unit-major balanced design (for the
#'   fold-specific Grams).
#' @param N_units,T Integer; units and time periods.
#' @param mult_grid Numeric; multipliers of the theory scale to search (the grid
#'   spans below and above `1.0` so the CV sees the feasibility edge).
#' @param nfolds Integer; CV folds over units.
#' @param riesz_max_iter,riesz_tol Nodewise-solver controls; `riesz_tol` is the
#'   convergence tolerance and `riesz_max_iter` the default source for
#'   `cv_fold_max_iter` (below).
#' @param gate_max_iter Integer; iteration cap for the full-data feasibility gate
#'   ONLY (the gate just classifies feasible/infeasible, so a smaller cap is
#'   cheap); floored at `riesz_max_iter` if that is smaller.
#' @param cv_fold_max_iter Integer or `NULL`; iteration cap for the CV *fold*
#'   solves (which only rank grid points). `NULL` -> `min(riesz_max_iter, 5000L)`:
#'   a no-op at the default `riesz_max_iter`, but it bounds fold work when that is
#'   raised (#384). A fold solve hitting this cap without converging bails its
#'   grid point.
#' @param cv_time_budget Numeric; wall-clock backstop in seconds (`Inf` = off,
#'   fully deterministic). If it fires, the CV stops and falls back to the theory
#'   scale (`lambda_c = 1.0`) with a warning.
#' @return A list: `lambda_c` (the selected constant, or `1.0` on fallback),
#'   `fallback` (logical), `fallback_reason` (`"infeasible"` / `"all_bailed"` /
#'   `"time"` / `NA`), `cv_loss` / `feasible` / `bailed` (length-`mult_grid`),
#'   `mult_grid`.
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
	# The CV fold solves only RANK grid points, so they get their own iteration cap
	# (#384), decoupled from `riesz_max_iter` (the FINAL deployed solve keeps that in
	# full). Capped at 5000: a converged nodewise solve is identical regardless of the
	# cap, well-conditioned folds converge in << 5000 sweeps, and pathological
	# (adversarial p >> n) folds never converge -- so it is a no-op for normal fits and
	# bounds the fold work on the hard draws. Never exceeds `riesz_max_iter`.
	if (is.null(cv_fold_max_iter)) {
		cv_fold_max_iter <- min(as.integer(riesz_max_iter), 5000L)
	}
	# Theory anchor; the grid is `mult_grid * lam0` (pure-constant units).
	lam0 <- lambda_node_default(
		p = p,
		N = N_units,
		const = 1.0,
		scale = max(abs(a))
	)
	gate_iter <- min(gate_max_iter, riesz_max_iter)

	# --- Feasibility gate (full data): only KKT-feasible grid points compete. ---
	# Deliberately conservative: a grid point qualifies only if the reduced-budget
	# (`gate_iter`) solve BOTH converges AND certifies `||Sig v - a||_inf <= lambda`.
	# The deployed solve (debiasedATT() / .build_regression_if_highdim()) runs the
	# full `riesz_max_iter` budget and accepts feasibility regardless of `converged`,
	# so the gate can in principle exclude a lambda that becomes feasible only after
	# more iterations, biasing selection toward larger (better-conditioned) constants.
	# That is the safe direction for a pre-filter (CV competes only among confidently
	# feasible candidates) and was not observed to bite; revisit under the #88
	# coverage work if the feasible edge must extend to smaller lambda.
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
		# No feasible grid point -> documented theory-scale fallback.
		return(.fallback("infeasible"))
	}

	# --- Unit-fold CV of the Riesz loss over the feasible grid points. ---
	# Data-derived fold seed (the only RNG draw; RNG state preserved). Unit-major
	# balanced panel: unit i occupies rows ((i-1)*T + 1):(i*T). Two configs sharing
	# `N*T` share this fold seed, which is harmless: the seed only fixes the draw
	# of fold ids, so reuse just means the same draw (still a valid split). The
	# draw is assigned to units in the order `.cv_unit_order()` computes from the
	# design alone, since the Riesz loss has no response in it.
	cv_seed <- as.integer(min(as.numeric(N_units) * T, .Machine$integer.max))
	ord <- .cv_unit_order(X, N_units, T)
	fold <- .with_preserved_rng(
		cv_seed,
		.cv_unit_folds(N_units, nfolds, ord)
	)
	unit_of_row <- rep(seq_len(N_units), each = T)
	# CV of the Riesz loss over the feasible grid points, looped FOLD-OUTER / grid-inner:
	# each fold's train/test Gram is built ONCE (the ~|grid|x crossprod saving) yet only
	# the CURRENT fold's two p x p Grams are ever live. A grid-outer loop with all nfolds
	# Grams hoisted was ~nfolds x peak memory (~5.7 GB at p = 8438), risking OOM at the
	# very p >> n scale this fix targets (#384 review); fold-outer keeps the saving AND
	# the ~1-fold footprint. Each grid point accumulates its fold losses across the outer
	# loop; a fold solve that hits the cap without converging BAILS its point (excluded,
	# and skipped in the remaining folds) rather than scoring a non-converged direction.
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
				# Non-convergence bail (#384): a fold direction that hit the cap without
				# converging would give a held-out loss from an unreliable direction,
				# which can win the argmin. Exclude this grid point (and skip it in the
				# remaining folds) rather than score garbage.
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

	# A feasible point is fully scored iff it converged in EVERY fold (never bailed) and
	# the sweep ran all folds (no time-out); its loss is the fold mean, kept by original
	# grid index. A `cv_time_budget` that fires leaves the sweep incomplete, so nothing
	# is fully scored -> theory-scale fallback (the bail already keeps the budget from
	# being spent on non-converging points, so a best-so-far is unnecessary).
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
		# Every feasible grid point bailed -> theory-scale fallback.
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

#' @title Validate high-dimensional nodewise-solver arguments
#' @description Shared validator for the high-dimensional nodewise-solver
#'   controls of [simultaneousCIs()] and [debiasedATT()] (#614, #612).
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
