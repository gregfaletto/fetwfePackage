# CV selection of the high-dimensional debiasing constant lambda_c.

skip_on_cran()

# Singular p > n synthetic fixture.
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

test_that(".cv_lambda_node selects a feasible grid constant", {
	s <- .cv295_synth()
	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	expect_false(r$fallback)
	expect_true(r$lambda_c %in% r$mult_grid)
	expect_true(r$feasible[match(r$lambda_c, r$mult_grid)])
})

test_that(".cv_lambda_node only scores feasible grid points", {
	s <- .cv295_synth()
	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	expect_true(all(is.na(r$cv_loss[!r$feasible])))
	expect_true(all(!is.na(r$cv_loss[r$feasible])))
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
	expect_identical(.Random.seed, state0)
	set.seed(123L)
	r2 <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	expect_identical(r1$lambda_c, r2$lambda_c)
	expect_equal(r1$cv_loss, r2$cv_loss)
})

# Folds use a design-derived unit order (#524); assert no fallback (all-NA loss).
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
	# Vanishing penalties fail KKT feasibility in the gate budget.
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
	# Tiny cap bails feasible grid points whose fold solves do not converge.
	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T, cv_fold_max_iter = 1L)
	expect_true(any(r$bailed))
	feas <- r$feasible
	expect_identical(is.na(r$cv_loss[feas]), r$bailed[feas])
	if (!r$fallback) {
		expect_false(r$bailed[match(r$lambda_c, r$mult_grid)])
	}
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
	# This fixture's folds converge below 500 sweeps, so larger caps are a no-op.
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
	# Mocked clock advances 1 s per read so the 10 s budget expires mid-sweep.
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

# Raw high-dim panel (p > NT); supplied variances skip REML (mirrors
# test-debiased-att-highdim.R).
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
	expect_false(is.null(db$lambda_cv))
	expect_false(db$lambda_cv$fallback)
	expect_true(db$lambda_c %in% db$lambda_cv$mult_grid)
})

test_that("debiasedATT defaults to the fixed theory scale (cv is opt-in)", {
	db <- debiasedATT(hd295)
	expect_identical(db$lambda_c_selection, "fixed")
	expect_identical(db$lambda_c, 1.0)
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

	# Direct `.cv_lambda_node()` reference bypassing `.build_att_theta_direction()`
	# and `.resolve_highdim_lambda_c()`.
	X <- hd295$internal$X_final
	n <- nrow(X)
	p <- ncol(X)
	G <- hd295$G
	T_ <- hd295$T
	treat_inds <- hd295$treat_inds
	num_treats <- length(treat_inds)
	first_inds <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		hd295,
		G = G,
		T = T_
	)$first_inds
	sizes <- diff(c(first_inds, num_treats + 1L))
	cohort_of_treat <- rep(seq_len(G), times = sizes)
	a_beta_full <- numeric(p)
	for (g in seq_len(G)) {
		idx <- treat_inds[cohort_of_treat == g]
		a_beta_full[idx] <- hd295$cohort_probs[g] / length(idx)
	}
	A_ref <- genFullInvFusionTransformMat(
		first_inds = first_inds,
		T = T_,
		G = G,
		d = hd295$d,
		num_treats = num_treats,
		fusion_structure = hd295$fusion_structure,
		d_inv_treat = hd295$internal$d_inv_treat
	)
	a_att_ref <- as.numeric(crossprod(A_ref, a_beta_full))
	cv_ref <- fetwfe:::.cv_lambda_node(
		crossprod(X) / n,
		a_att_ref,
		X,
		hd295$N,
		T_
	)
	expect_false(cv_ref$fallback)
	expect_false(identical(cv_ref$lambda_c, 1.0))
	expect_identical(db$lambda_c, cv_ref$lambda_c)
	expect_identical(sc$lambda_c, cv_ref$lambda_c)
})

test_that("the fixed lambda_c escape hatch is unchanged by the cv feature", {
	d_default <- debiasedATT(hd295)
	d_fixed1 <- debiasedATT(hd295, lambda_c = 1.0)
	expect_identical(d_fixed1$lambda_c_selection, "fixed")
	expect_equal(d_default$att, d_fixed1$att)
	expect_equal(d_default$se, d_fixed1$se)
})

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
	# Validate lambda_c even under method = "analytic" instead of silently ignoring it.
	expect_error(
		simultaneousCIs(hd295, method = "analytic", lambda_c = "garbage")
	)
})

# Pin lam0 = lambda_node_default(..., scale = max(abs(a))) via its feasible set.
test_that(".cv_lambda_node's grid anchors on scale = max(abs(a)) (#366)", {
	s <- .cv295_synth()
	expect_gt(abs(max(abs(s$a)) - 1), 0.5) # avoid max|a| == 1

	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)

	lam0 <- lambda_node_default(
		p = ncol(s$Sig),
		N = s$N_units,
		const = 1.0,
		scale = max(abs(s$a))
	)
	# Read gate defaults from formals() so the reconstruction tracks default changes.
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

test_that(".cv_lambda_node() uses at most one fold per unit (#667)", {
	set.seed(667)
	N <- 4L
	T <- 6L
	X <- matrix(rnorm(N * T * 3), N * T, 3)
	Sig <- crossprod(X) / nrow(X)
	a <- c(1, 0, 0)
	r <- .cv_lambda_node(Sig, a, X, N, T)
	expect_false(r$fallback)
	# With 4 units the folds are leave-one-unit-out; compute that loss by hand.
	lam0 <- lambda_node_default(p = 3L, N = N, scale = max(abs(a)))
	held_out_loss <- function(i, m) {
		te <- ((i - 1L) * T + 1L):(i * T)
		v <- as.numeric(riesz_lasso(
			crossprod(X[-te, ]) / ((N - 1L) * T),
			a,
			m * lam0
		))
		0.5 * sum(v * (crossprod(X[te, ]) / T) %*% v) - sum(a * v)
	}
	loo <- vapply(
		r$mult_grid,
		function(m) mean(vapply(seq_len(N), held_out_loss, numeric(1), m = m)),
		numeric(1)
	)
	expect_equal(r$cv_loss, loo)
	expect_identical(r$lambda_c, r$mult_grid[which.min(loo)])
})

test_that(".cv_lambda_node() keeps 5 folds when there are more units (#667)", {
	s <- .cv295_synth()
	loss <- function(...) {
		.cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T, ...)$cv_loss
	}
	default <- loss()
	expect_equal(default, loss(nfolds = 5L))
	expect_false(isTRUE(all.equal(default, loss(nfolds = s$N_units))))
})

test_that("simultaneousCIs(lambda_c = \"cv\") works with fewer than 5 units (#667)", {
	co <- genCoefs(G = 1, T = 2, d = 5, density = 0.5, eff_size = 2, seed = 1)
	for (N in 2:4) {
		dat <- simulateData(
			co,
			N = N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 1
		)
		fit <- suppressWarnings(fetwfeWithSimulatedData(dat))
		b <- simultaneousCIs(
			fit,
			family = "cohort",
			method = "bootstrap",
			lambda_c = "cv",
			B = 100,
			seed = 1
		)
		expect_false(b$lambda_cv$fallback)
		expect_true(b$lambda_c %in% b$lambda_cv$mult_grid)
		width <- b$ci$simultaneous_ci_high - b$ci$simultaneous_ci_low
		expect_true(all(is.finite(width) & width > 0))
	}
})

test_that(".cv_lambda_node() falls back without a usable fold (#667)", {
	s <- .cv295_synth()
	expect_warning(
		r <- .cv_lambda_node(s$Sig, s$a, s$X[seq_len(s$T), ], 1L, s$T),
		"at least 2 units"
	)
	expect_identical(r$fallback_reason, "too_few_units")
	expect_identical(r$lambda_c, 1.0)

	# An empty last fold has no held-out rows, so every loss is `NaN`.
	local_mocked_bindings(
		.cv_unit_folds = function(N_units, nfolds, ord) {
			rep_len(seq_len(nfolds - 1L), N_units)
		},
		.package = "fetwfe"
	)
	r <- .cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T)
	expect_identical(r$fallback_reason, "nonfinite")
	expect_identical(r$lambda_c, 1.0)
})

test_that(".cv_lambda_node()'s time budget covers the feasibility gate (#667)", {
	s <- .cv295_synth()
	solves <- 0
	real_solver <- riesz_lasso
	# The mocked clock advances 1 s per solve.
	local_mocked_bindings(
		.cv_elapsed = function() solves,
		riesz_lasso = function(...) {
			solves <<- solves + 1
			real_solver(...)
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
			cv_time_budget = 7
		),
		"cv_time_budget"
	)
	expect_identical(r$fallback_reason, "time")
	# The gate solves the 8 grid points, and no fold is solved after it.
	expect_identical(solves, 8)
})

test_that(".cv_lambda_node()'s time budget stops a sweep inside its last fold (#573)", {
	s <- .cv295_synth()
	solves <- 0
	real_solver <- riesz_lasso
	# The mocked clock advances 1 s per solve.
	local_mocked_bindings(
		.cv_elapsed = function() solves,
		riesz_lasso = function(...) {
			solves <<- solves + 1
			real_solver(...)
		},
		.package = "fetwfe"
	)
	node <- function(...) {
		solves <<- 0
		.cv_lambda_node(s$Sig, s$a, s$X, s$N_units, s$T, ...)
	}
	expect_false(node()$fallback)
	full <- solves
	expect_warning(r <- node(cv_time_budget = full - 2), "cv_time_budget")
	expect_identical(r$fallback_reason, "time")
	# The last grid point of the last fold is not solved.
	expect_identical(solves, full - 1)
})

test_that("riesz_lasso() computes the feasibility from its result (#667)", {
	# Badly scaled, so that running updates of `Sig %*% v` drift measurably.
	R <- matrix(c(1, 0.6, 0.6, 0.6, 1, 0, 0.6, 0, 1), 3)
	D <- diag(c(1e-4, 1, 1e4))
	Sig <- D %*% R %*% D
	a <- c(1, 1 / (0.6 * 1e-4), 1)
	v <- riesz_lasso(Sig, a, 0.01)
	expect_equal(
		attr(v, "feasibility"),
		max(abs(as.numeric(Sig %*% v) - a))
	)
})
