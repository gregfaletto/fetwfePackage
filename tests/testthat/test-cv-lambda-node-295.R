# Tests for CV-selecting the high-dimensional debiasing constant lambda_c (#295).
#
# The high-dim (p >= NT) nodewise penalty is
#   lambda_node = lambda_c * max(|a|) * sqrt(log(p) / N).
# Historically lambda_c was a fixed constant (default the theory scale 1.0). #295
# adds `lambda_c = "cv"`, which selects the constant per fit by cross-validating
# the unit-level Riesz loss 0.5 v'Sig v - a'v over the KKT-feasible region (the
# desparsified-lasso / auto-DML standard), with a fall back to 1.0 when no grid
# penalty is feasible. The same CV (on the overall-ATT direction) serves both the
# debiasedATT() point estimate and every simultaneousCIs() band effect, so one
# constant is shared and the selection is deterministic.

# High-dim CV lambda_node and helper tests; skipped on CRAN for runtime (#495).
skip_on_cran()

# ---- A fast synthetic high-dim case for direct .cv_lambda_node() tests --------
# p > n so Sig = X'X/n is singular (the regime the nodewise solve exists for).
.cv295_synth <- function() {
	set.seed(42)
	N_units <- 12L
	T <- 5L
	n <- N_units * T
	p <- 80L
	X <- matrix(stats::rnorm(n * p), n, p)
	list(
		Sig = crossprod(X) / n,
		a = c(stats::rnorm(5), rep(0, p - 5)) * 0.3,
		X = X,
		N_units = N_units,
		T = T
	)
}

# ============================ helper-level tests =============================

test_that(".cv_lambda_node selects a feasible grid constant", {
	s <- .cv295_synth()
	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	expect_false(r$fallback)
	# The selection is one of the grid multipliers ...
	expect_true(r$lambda_c %in% r$mult_grid)
	# ... and it is one that actually passed the KKT-feasibility gate.
	expect_true(r$feasible[match(r$lambda_c, r$mult_grid)])
})

test_that(".cv_lambda_node only scores feasible grid points", {
	s <- .cv295_synth()
	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	# A CV loss exists for exactly the feasible grid points (NA elsewhere): the
	# minimizer is taken only over feasible candidates.
	expect_true(all(is.na(r$cv_loss[!r$feasible])))
	expect_true(all(!is.na(r$cv_loss[r$feasible])))
	# The picked multiplier minimizes the loss over the feasible set.
	feas <- which(r$feasible)
	expect_identical(
		r$lambda_c,
		r$mult_grid[feas[which.min(r$cv_loss[feas])]]
	)
})

test_that(".cv_lambda_node is deterministic and preserves the ambient RNG", {
	s <- .cv295_synth()
	set.seed(7L)
	state0 <- .Random.seed
	r1 <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	# The data-seeded fold draw is restored: ambient .Random.seed is untouched.
	expect_identical(.Random.seed, state0)
	# Re-running (even from a different ambient seed) gives the same selection.
	set.seed(123L)
	r2 <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	expect_identical(r1$lambda_c, r2$lambda_c)
	expect_equal(r1$cv_loss, r2$cv_loss)
})

# The unit folds are drawn over an order computed from the design (#524), so
# permuting the units' row blocks leaves every grid point's CV loss unchanged.
# A fallback returns an all-NA `cv_loss`, so the fits are asserted not to fall
# back.
test_that(".cv_lambda_node's CV loss does not change when the units are permuted (#524)", {
	s <- .cv295_synth()
	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	expect_false(r$fallback)
	set.seed(5246)
	for (k in 1:6) {
		units <- sample(s$N_units)
		rows <- rep((units - 1L) * s$T, each = s$T) +
			rep.int(seq_len(s$T), s$N_units)
		X <- s$X[rows, , drop = FALSE]
		rk <- .cv_lambda_node(crossprod(X) / nrow(X), s$a, X, s$N_units, s$T)
		expect_false(rk$fallback, info = paste("permutation", k))
		expect_equal(rk$cv_loss, r$cv_loss, info = paste("permutation", k))
		expect_identical(
			rk$lambda_c,
			r$lambda_c,
			info = paste("permutation", k)
		)
	}
})

test_that(".cv_lambda_node falls back to the theory scale when nothing is feasible", {
	s <- .cv295_synth()
	# A grid of vanishingly small penalties: the solver cannot reach KKT
	# feasibility (||Sig v - a||_inf <= lambda) for any of them in the gate budget.
	r <- .cv_lambda_node(
		s$Sig,
		s$a,
		s$X,
		s$N_units,
		s$T,
		mult_grid = c(1e-8, 1e-7)
	)
	expect_true(r$fallback)
	expect_identical(r$lambda_c, 1.0)
	expect_true(all(!r$feasible))
	expect_true(all(is.na(r$cv_loss)))
})

test_that(".cv_lambda_node bails feasible points whose fold solves don't converge (#384)", {
	s <- .cv295_synth()
	# A tiny fold-solve cap: feasible grid points whose fold directions need real
	# iterations can no longer converge, so they BAIL (are excluded) rather than being
	# scored from a non-converged direction -- and it returns instantly instead of
	# spinning at the full `riesz_max_iter` (the #384 hang).
	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T, cv_fold_max_iter = 1L)
	# The mechanism is exercised (at least one feasible point bailed).
	expect_true(any(r$bailed))
	# Among feasible grid points, a missing CV loss is EXACTLY the bailed set -- the
	# bail is the reason a feasible point has no score.
	feas <- r$feasible
	expect_identical(is.na(r$cv_loss[feas]), r$bailed[feas])
	# The selected constant is never a bailed point (unless we fell back to 1.0).
	if (!r$fallback) {
		expect_false(r$bailed[match(r$lambda_c, r$mult_grid)])
	}
	# Deterministic.
	r2 <- .cv_lambda_node(
		s$Sig,
		s$a,
		s$X,
		s$N_units,
		s$T,
		cv_fold_max_iter = 1L
	)
	expect_identical(r$bailed, r2$bailed)
	expect_identical(r$lambda_c, r2$lambda_c)
})

test_that(".cv_lambda_node selection is invariant to the fold cap on a normal fit (#384 no-op)", {
	s <- .cv295_synth()
	# This fit's fold solves converge in far fewer than 100 sweeps. The guard is a
	# no-op for normal fits; only pathological non-converging folds change.
	base <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	for (cap in c(500L, 5000L, 20000L)) {
		r <- .cv_lambda_node(
			s$Sig,
			s$a,
			s$X,
			s$N_units,
			s$T,
			cv_fold_max_iter = cap
		)
		expect_identical(r$lambda_c, base$lambda_c)
		expect_equal(r$cv_loss, base$cv_loss)
		expect_false(any(r$bailed))
	}
})

test_that(".cv_lambda_node wall-clock backstop stops early and falls back (#384)", {
	s <- .cv295_synth()
	# The mocked clock starts at 1e9 s, past any real session's uptime, and each
	# read advances it one second, so the 10 s budget runs out before the fold
	# sweep can finish.
	now <- 1e9
	local_mocked_bindings(
		.cv_elapsed = function() {
			now <<- now + 1
			now
		},
		.package = "fetwfe"
	)
	expect_warning(
		r <- .cv_lambda_node(
			s$Sig,
			s$a,
			s$X,
			s$N_units,
			s$T,
			cv_time_budget = 10
		),
		"cv_time_budget"
	)
	expect_true(r$fallback)
	expect_identical(r$fallback_reason, "time")
	expect_identical(r$lambda_c, 1.0)
})

test_that(".cv_lambda_node's backstop does not fire while the clock stands still (#570)", {
	s <- .cv295_synth()
	base <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	local_mocked_bindings(.cv_elapsed = function() 1e9, .package = "fetwfe")
	expect_no_warning(
		r <- .cv_lambda_node(
			s$Sig,
			s$a,
			s$X,
			s$N_units,
			s$T,
			cv_time_budget = 1e-6
		)
	)
	expect_false(r$fallback)
	expect_identical(r$lambda_c, base$lambda_c)
	expect_equal(r$cv_loss, base$cv_loss)
})

test_that(".cv_elapsed() reads proc.time()'s elapsed seconds (#570)", {
	before <- proc.time()[["elapsed"]]
	e <- .cv_elapsed()
	after <- proc.time()[["elapsed"]]
	expect_type(e, "double")
	expect_length(e, 1L)
	expect_null(attributes(e))
	expect_gte(e, before)
	expect_lte(e, after)
})

# ===================== end-to-end tests on a real p >= NT fit =================
# A genuine high-dim fetwfe fit (N=20, T=8, d=12 => p=376 >> NT=160). The
# simulator enforces N >= (G+1)(d+1), so build the raw panel directly and supply
# the noise variances to bypass REML (mirrors test-debiased-att-highdim.R).
.cv295_panel <- function() {
	set.seed(3)
	N <- 20L
	T <- 8L
	d <- 12L
	cohort_of_unit <- c(rep(0L, 8), rep(2L, 4), rep(3L, 4), rep(4L, 4))
	eff <- c(`2` = 0.5, `3` = 1.75, `4` = 3.0)
	covs <- matrix(stats::rnorm(N * d), N, d)
	do.call(
		rbind,
		lapply(seq_len(N), function(i) {
			g <- cohort_of_unit[i]
			df <- data.frame(
				unit = sprintf("u%02d", i),
				year = 1:T,
				treat = as.integer(g > 0 & (1:T) >= g)
			)
			for (j in 1:d) {
				df[[paste0("x", j)]] <- covs[i, j]
			}
			te <- if (g > 0) eff[[as.character(g)]] else 0
			df$y <- 0.3 *
				(1:T) /
				T +
				te * df$treat +
				0.2 * covs[i, 1] +
				stats::rnorm(T, 0, 0.4)
			df
		})
	)
}

.cv295_fit <- function(gls = TRUE) {
	args <- list(
		pdata = .cv295_panel(),
		time_var = "year",
		unit_var = "unit",
		treatment = "treat",
		covs = paste0("x", 1:12),
		response = "y",
		q = 0.5,
		verbose = FALSE
	)
	if (gls) {
		args$sig_eps_sq <- 0.16
		args$sig_eps_c_sq <- 0.1
	} else {
		args$gls <- FALSE
	}
	do.call(fetwfe, args)
}

hd295 <- .cv295_fit(gls = TRUE)
hd295_nogls <- .cv295_fit(gls = FALSE)

test_that("debiasedATT(lambda_c = 'cv') selects and reports the CV constant", {
	db <- debiasedATT(hd295, lambda_c = "cv")
	expect_identical(db$lambda_c_selection, "cv")
	expect_true(is.numeric(db$lambda_c) && db$lambda_c > 0)
	expect_true(is.finite(db$att))
	expect_true(is.finite(db$se) && db$se > 0)
	# The CV diagnostics ride along only on the "cv" path.
	expect_false(is.null(db$lambda_cv))
	expect_false(db$lambda_cv$fallback)
	expect_true(db$lambda_c %in% db$lambda_cv$mult_grid)
})

test_that("debiasedATT defaults to the fixed theory scale (cv is opt-in)", {
	db <- debiasedATT(hd295)
	expect_identical(db$lambda_c_selection, "fixed")
	expect_identical(db$lambda_c, 1.0)
	# No CV diagnostics when the constant is fixed.
	expect_null(db$lambda_cv)
})

test_that("debiasedATT(lambda_c = 'cv') works on a gls = FALSE (real-data) fit", {
	db <- debiasedATT(hd295_nogls, lambda_c = "cv")
	expect_identical(db$lambda_c_selection, "cv")
	expect_true(is.finite(db$att))
	expect_true(is.finite(db$se) && db$se > 0)
})

test_that("debiasedATT is deterministic at lambda_c = 'cv'", {
	a <- debiasedATT(hd295, lambda_c = "cv")
	b <- debiasedATT(hd295, lambda_c = "cv")
	expect_identical(a$lambda_c, b$lambda_c)
	expect_equal(a$att, b$att)
	expect_equal(a$se, b$se)
})

test_that("point estimate and bootstrap band share one CV constant (#295)", {
	# The fixture's cohorts adopt in consecutive periods, so the band's overall-ATT
	# direction equals debiasedATT()'s exactly; CVing it with the same data seed
	# resolves to the identical constant -- one constant for the point estimate and
	# every band effect (the auto-DML convention). (For scattered adoption times
	# high-dim debiasedATT() is unsupported; the band alone still CVs deterministically.)
	db <- debiasedATT(hd295, lambda_c = "cv")
	sc <- simultaneousCIs(
		hd295,
		family = "cohort",
		method = "bootstrap",
		B = 100L,
		seed = 1L,
		lambda_c = "cv"
	)
	expect_identical(sc$lambda_c_selection, "cv")
	expect_identical(sc$lambda_c, db$lambda_c)
})

test_that("the fixed lambda_c escape hatch is unchanged by the cv feature", {
	# Selecting the (formerly only) fixed constant explicitly still reports
	# "fixed" and reproduces the default path.
	d_default <- debiasedATT(hd295)
	d_fixed1 <- debiasedATT(hd295, lambda_c = 1.0)
	expect_identical(d_fixed1$lambda_c_selection, "fixed")
	expect_equal(d_default$att, d_fixed1$att)
	expect_equal(d_default$se, d_fixed1$se)
})

# ============================== validation ===================================

test_that("lambda_c rejects anything but a positive number or 'cv'", {
	expect_error(debiasedATT(hd295, lambda_c = "nope"))
	expect_error(debiasedATT(hd295, lambda_c = -1))
	expect_error(debiasedATT(hd295, lambda_c = 0))
	expect_error(debiasedATT(hd295, lambda_c = c(1, 2)))
	expect_error(
		simultaneousCIs(
			hd295,
			method = "bootstrap",
			lambda_c = "nope",
			B = 50L
		)
	)
	expect_error(
		simultaneousCIs(
			hd295,
			method = "bootstrap",
			lambda_c = -1,
			B = 50L
		)
	)
	# Validated regardless of method (symmetric with debiasedATT), even though
	# lambda_c is only USED on the high-dim bootstrap path: a garbage value under
	# method = "analytic" should error rather than be silently ignored.
	expect_error(
		simultaneousCIs(hd295, method = "analytic", lambda_c = "garbage")
	)
})

# ---- Absolute pin on the theory anchor `lam0` (#366) --------------------------
# `.cv_lambda_node()` is the FOURTH live copy of the penalty-scale convention
# `scale = max(abs(a))` (the other three were folded into .solve_nodewise() by
# #366). Its selected `lambda_c` is only transferable to the deployed solve
# because both anchor on the same scale -- the #295 Decision D2 claim that one
# `lambda_c` serves the point estimate AND the band.
#
# This assertion pins `lam0`'s observable consequence rather than `lam0`
# itself, since the function does not return it: the feasible set is exactly the
# grid points whose KKT certificate clears `mult_grid[k] * lam0`, reconstructed
# here from `max(abs(a))` independently.
test_that(".cv_lambda_node's grid anchors on scale = max(abs(a)) (#366)", {
	s <- .cv295_synth()
	expect_gt(abs(max(abs(s$a)) - 1), 0.5) # guard: the fixture is not the max|a| == 1 trap

	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)

	lam0 <- lambda_node_default(
		p = ncol(s$Sig),
		N = s$N_units,
		const = 1.0,
		scale = max(abs(s$a))
	)
	# Read the gate's budget from the function under test rather than re-deriving
	# it from literals. Hardcoding 500L / 1e-9 was measured to fail SILENTLY when
	# either default moves: changing gate_max_iter to 1000L, or riesz_tol to 1e-8,
	# left this file green while the reconstruction quietly stopped mirroring the
	# gate it claims to reconstruct.
	.fm <- formals(fetwfe:::.cv_lambda_node)
	gate_iter <- eval(.fm$gate_max_iter)
	gate_tol <- eval(.fm$riesz_tol)

	feasible_expected <- vapply(
		r$mult_grid,
		function(m) {
			v <- riesz_lasso(
				s$Sig,
				s$a,
				m * lam0,
				max_iter = gate_iter,
				tol = gate_tol
			)
			isTRUE(attr(v, "converged")) &&
				.riesz_feasible(attr(v, "feasibility"), m * lam0)
		},
		logical(1)
	)
	expect_identical(r$feasible, feasible_expected)
})
