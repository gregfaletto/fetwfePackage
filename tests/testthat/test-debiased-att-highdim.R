# High-dimensional (p >= NT) debiasedATT() and riesz_lasso() tests
# (paper Theorem `debiased.highdim.thm`).

skip_on_cran()

# Naive coordinate-descent reference: recomputes (Sig v)_j directly (no rank-1
# update) to validate the package's rank-1 maintenance.
.ref_riesz_naive <- function(Sig, a, lambda, max_iter = 5000L, tol = 1e-12) {
	p <- length(a)
	v <- numeric(p)
	dg <- diag(Sig)
	conv <- FALSE
	for (it in seq_len(max_iter)) {
		mc <- 0
		for (j in seq_len(p)) {
			if (dg[j] <= 0) {
				next
			}
			Sv_j <- sum(Sig[j, ] * v)
			cj <- Sv_j - dg[j] * v[j]
			rho <- a[j] - cj
			vj <- sign(rho) * max(0, abs(rho) - lambda) / dg[j]
			dv <- vj - v[j]
			if (dv != 0) {
				v[j] <- vj
				ad <- abs(dv)
				if (ad > mc) {
					mc <- ad
				}
			}
		}
		if (mc < tol) {
			conv <- TRUE
			break
		}
	}
	v
}

.psd_gram <- function(p = 40L, n = 200L, seed = 11L) {
	set.seed(seed)
	M <- matrix(stats::rnorm(n * p), n, p)
	crossprod(M) / n
}

# Hand-built p >= NT panel: N = 20, T = 8, d = 12 => p = 376 >> NT = 160.
.make_highdim_panel <- function() {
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

.make_highdim_fit <- function(pdata = .make_highdim_panel()) {
	fetwfe(
		pdata = pdata,
		time_var = "year",
		unit_var = "unit",
		treatment = "treat",
		covs = paste0("x", 1:12),
		response = "y",
		q = 0.5,
		verbose = FALSE,
		sig_eps_sq = 0.16,
		sig_eps_c_sq = 0.1
	)
}

# gls = FALSE sibling without supplied variances (bypassing REML); cluster-robust
# SE in debiasedATT() needs no Omega.
.make_highdim_fit_nogls <- function() {
	fetwfe(
		pdata = .make_highdim_panel(),
		time_var = "year",
		unit_var = "unit",
		treatment = "treat",
		covs = paste0("x", 1:12),
		response = "y",
		q = 0.5,
		verbose = FALSE,
		gls = FALSE
	)
}

hd_fix <- .make_highdim_fit()
hd_fix_nogls <- .make_highdim_fit_nogls()

test_that("riesz_lasso matches an independent naive implementation (machine precision)", {
	Sig <- .psd_gram(p = 40L)
	set.seed(101)
	a <- stats::rnorm(40) * 0.5
	lam <- 0.05
	v_pkg <- riesz_lasso(Sig, a, lam, max_iter = 5000L, tol = 1e-12)
	v_nai <- .ref_riesz_naive(Sig, a, lam, max_iter = 5000L, tol = 1e-12)
	expect_lt(max(abs(v_pkg - v_nai)), 1e-12)
	expect_true(attr(v_pkg, "converged"))
})

test_that("riesz_lasso reduces to the exact inverse as lambda -> 0 (fixed-p boundary)", {
	Sig <- .psd_gram(p = 40L)
	set.seed(102)
	a <- stats::rnorm(40) * 0.5
	v <- riesz_lasso(Sig, a, 1e-10, max_iter = 2e5L, tol = 1e-12)
	expect_lt(max(abs(v - solve(Sig, a))), 1e-7)
	expect_true(attr(v, "converged"))
})

test_that("riesz_lasso satisfies its KKT feasibility certificate when converged", {
	Sig <- .psd_gram(p = 30L, seed = 7L)
	set.seed(103)
	a <- stats::rnorm(30)
	lam <- 0.1
	v <- riesz_lasso(Sig, a, lam, max_iter = 5000L, tol = 1e-12)
	# KKT for the l1-penalized objective: ||Sig v - a||_inf <= lambda.
	expect_true(attr(v, "converged"))
	expect_lte(attr(v, "feasibility"), lam * (1 + 1e-9))
	expect_equal(attr(v, "feasibility"), max(abs(Sig %*% v - a)))
})

test_that("riesz_lasso leaves all-zero (dead) columns at zero without NaNs", {
	Sig <- .psd_gram(p = 20L, seed = 5L)
	Sig[5, ] <- 0
	Sig[, 5] <- 0
	set.seed(104)
	a <- stats::rnorm(20)
	v <- riesz_lasso(Sig, a, 0.05)
	expect_identical(v[5], 0)
	expect_true(all(is.finite(v)))
})

test_that("riesz_lasso is deterministic", {
	Sig <- .psd_gram(p = 25L, seed = 9L)
	set.seed(105)
	a <- stats::rnorm(25)
	v1 <- riesz_lasso(Sig, a, 0.07)
	v2 <- riesz_lasso(Sig, a, 0.07)
	expect_identical(as.numeric(v1), as.numeric(v2))
	expect_equal(attr(v1, "feasibility"), attr(v2, "feasibility"))
})

test_that("lambda_node_default is the theory-scaled rate c * scale * sqrt(log p / N)", {
	expect_equal(lambda_node_default(p = 100, N = 25), sqrt(log(100) / 25))
	expect_equal(
		lambda_node_default(p = 376, N = 20, const = 2, scale = 3),
		2 * 3 * sqrt(log(376) / 20)
	)
})

test_that("the high-dim fixture really is p >= NT and fits with q < 1", {
	X <- hd_fix$internal$X_final
	expect_gte(ncol(X), nrow(X))
	expect_true(isTRUE(hd_fix$internal$calc_ses))
})

test_that("debiasedATT runs in the p >= NT regime and returns nodewise diagnostics", {
	db <- debiasedATT(hd_fix)
	# lambda_cv is only added under lambda_c = "cv".
	expect_identical(
		names(db),
		c(
			"att",
			"se",
			"ci_low",
			"ci_high",
			"var_reg",
			"var_weight",
			"var_means",
			"feasibility",
			"converged",
			"lambda_node",
			"lambda_c",
			"lambda_c_selection"
		)
	)
	expect_identical(db$lambda_c_selection, "fixed")
	expect_true(is.finite(db$att))
	expect_gt(db$se, 0)
	expect_true(is.finite(db$se))
	expect_gt(db$var_reg, 0)
	expect_gt(db$var_weight, 0)
	expect_equal(db$se, sqrt(db$var_reg + db$var_weight + db$var_means))
	expect_lt(db$ci_low, db$att)
	expect_lt(db$att, db$ci_high)
	expect_false(isTRUE(all.equal(db$att, hd_fix$att_hat)))
})

test_that("the nodewise direction meets its feasibility certificate end-to-end", {
	db <- debiasedATT(hd_fix)
	expect_true(db$converged)
	# KKT bound ||Sig v - a||_inf <= lambda_node (Theorem `debiased.highdim.thm`).
	expect_lte(db$feasibility, db$lambda_node * (1 + 1e-9))
	expect_gt(db$lambda_node, 0)
})

test_that("the high-dim branch is load-bearing: the fixed-p inverse explodes on the singular Gram", {
	X <- hd_fix$internal$X_final
	n <- nrow(X)
	p <- ncol(X)
	Sig <- crossprod(X) / n
	G <- hd_fix$G
	Tt <- hd_fix$T
	dd <- hd_fix$d
	ti <- hd_fix$treat_inds
	cp <- hd_fix$cohort_probs
	num_treats <- length(ti)
	fi <- getFirstInds(G = G, T = Tt)
	cot <- rep(seq_len(G), times = (Tt - 1):(Tt - G))
	a_beta <- numeric(p)
	for (g in seq_len(G)) {
		idx <- ti[cot == g]
		a_beta[idx] <- cp[g] / length(idx)
	}
	A <- genFullInvFusionTransformMat(
		first_inds = fi,
		T = Tt,
		G = G,
		d = dd,
		num_treats = num_treats,
		fusion_structure = hd_fix$fusion_structure,
		d_inv_treat = hd_fix$internal$d_inv_treat
	)
	a_th <- as.numeric(crossprod(A, a_beta))

	lam_node <- lambda_node_default(
		p = p,
		N = n / Tt,
		const = 1.0,
		scale = max(abs(a_th))
	)
	v_node <- riesz_lasso(Sig, a_th, lam_node)
	Xc <- sweep(X, 2L, colMeans(X))
	Sig_c <- crossprod(Xc) / n
	v_fixedp <- solve(Sig_c + (1e-6 * mean(diag(Sig_c))) * diag(p), a_th)

	expect_lt(max(abs(v_node)), 50)
	expect_gt(max(abs(v_fixedp)), 1e4)
	expect_gt(max(abs(v_fixedp)) / max(abs(v_node)), 100)

	# High-dim nuisance is the internal q = 1 fused lasso (not bridge theta_hat).
	th_q1 <- fetwfe:::.fit_q1_nuisance(
		X,
		as.numeric(hd_fix$internal$y_final),
		n / Tt,
		Tt
	)
	resid <- as.numeric(hd_fix$internal$y_final - th_q1[1] - X %*% th_q1[-1])
	att_recompute <- sum(c(0, a_th) * th_q1) + mean((X %*% v_node) * resid)
	db <- debiasedATT(hd_fix)
	expect_equal(db$lambda_node, lam_node)
	expect_equal(db$att, att_recompute)
})

test_that("lambda_c scales the nodewise penalty and shrinks the debiasing direction", {
	db1 <- debiasedATT(hd_fix, lambda_c = 1)
	db2 <- debiasedATT(hd_fix, lambda_c = 2)
	expect_equal(db2$lambda_node, 2 * db1$lambda_node)
	# At lambda_c = 2, lambda_node > ||a||_inf so v = 0 and att collapses to the
	# q = 1 plug-in (not bridge att_hat).
	expect_equal(db2$att, debiasedATT(hd_fix, lambda_c = 100)$att)
	expect_false(isTRUE(all.equal(db2$att, hd_fix$att_hat)))
	expect_false(isTRUE(all.equal(db1$att, db2$att)))
	expect_false(isTRUE(all.equal(db1$att, hd_fix$att_hat)))
})

test_that("debiasedATT warns when the nodewise solver does not fully resolve", {
	# Tiny penalty + capped iterations: KKT feasibility bound not met.
	expect_warning(
		debiasedATT(hd_fix, lambda_c = 1e-6, riesz_max_iter = 200L),
		"feasibility"
	)
	# Single sweep is feasible under loose penalty but unconverged.
	expect_warning(
		debiasedATT(hd_fix, riesz_max_iter = 1L),
		"more iterations"
	)
})

test_that("debiasedATT is deterministic in the high-dim regime", {
	a <- debiasedATT(hd_fix)
	b <- debiasedATT(hd_fix)
	expect_equal(a$att, b$att)
	expect_equal(a$se, b$se)
	expect_equal(a$lambda_node, b$lambda_node)
})

# CV folds use data-derived unit order, so unit relabeling leaves estimates unchanged.
test_that("debiasedATT() in the high-dim regime does not change when the units are relabeled (#524)", {
	panel <- .make_highdim_panel()
	units <- unique(panel$unit)
	att_fixed <- debiasedATT(hd_fix, lambda_c = 1)$att
	att_cv <- debiasedATT(hd_fix, lambda_c = "cv")$att
	set.seed(5245)
	for (k in 1:6) {
		ids <- stats::setNames(sprintf("v%02d", sample(length(units))), units)
		relabeled <- panel
		relabeled$unit <- unname(ids[relabeled$unit])
		fit <- .make_highdim_fit(relabeled)
		expect_equal(
			debiasedATT(fit, lambda_c = 1)$att,
			att_fixed,
			info = paste("relabeling", k)
		)
		expect_equal(
			debiasedATT(fit, lambda_c = "cv")$att,
			att_cv,
			info = paste("relabeling", k)
		)
	}
})

test_that("debiasedATT validates the high-dim solver arguments", {
	for (bad in list(0, -1, c(1, 2), Inf, -Inf, NaN, NA_real_, "bad")) {
		expect_error(
			debiasedATT(hd_fix, lambda_c = bad),
			"debiasedATT(): `lambda_c`",
			fixed = TRUE
		)
	}
	for (bad in list(0, -1, 1.5, 2147483647.5, -Inf, NA_real_, NaN)) {
		expect_error(
			debiasedATT(hd_fix, riesz_max_iter = bad),
			"debiasedATT(): `riesz_max_iter` must be a single positive integer.",
			fixed = TRUE
		)
	}
	for (bad in list(Inf, 2147483648, 3e9)) {
		expect_error(
			debiasedATT(hd_fix, riesz_max_iter = bad),
			"debiasedATT(): `riesz_max_iter` must be within +/- .Machine$integer.max (2147483647);",
			fixed = TRUE
		)
	}
	for (bad in list(0, -1e-9, Inf, -Inf, NaN, NA_real_)) {
		expect_error(
			debiasedATT(hd_fix, riesz_tol = bad),
			"debiasedATT(): `riesz_tol`",
			fixed = TRUE
		)
	}
	for (bad in list(0, -1, NA_real_, NaN, -Inf)) {
		expect_error(
			debiasedATT(hd_fix, cv_time_budget = bad),
			"debiasedATT(): `cv_time_budget`",
			fixed = TRUE
		)
	}
	expect_no_warning(
		expect_error(
			debiasedATT(hd_fix, lambda_c = "cv", riesz_max_iter = 3e9),
			"debiasedATT(): `riesz_max_iter` must be within +/- .Machine$integer.max (2147483647);",
			fixed = TRUE
		)
	)
})

test_that("debiasedATT() passes coerced integer riesz_max_iter to .solve_nodewise() (#614)", {
	real_solve <- fetwfe:::.solve_nodewise
	received_max_iter <- NULL
	testthat::with_mocked_bindings(
		.solve_nodewise = function(..., max_iter) {
			received_max_iter <<- max_iter
			real_solve(..., max_iter = max_iter)
		},
		{
			res <- debiasedATT(hd_fix, riesz_max_iter = 123)
			expect_s3_class(res, "debiased_att")
		},
		.package = "fetwfe"
	)
	expect_identical(received_max_iter, 123L)
})

test_that("gls = FALSE fits a p >= NT panel without supplied variances (#307)", {
	expect_s3_class(hd_fix_nogls, "fetwfe")
	expect_gte(
		ncol(hd_fix_nogls$internal$X_final),
		nrow(hd_fix_nogls$internal$X_final)
	)
	expect_false(isTRUE(hd_fix_nogls$internal$calc_ses))
	expect_true(is.na(hd_fix_nogls$sig_eps_sq))
	expect_true(is.na(hd_fix_nogls$sig_eps_c_sq))
	av2 <- hd_fix_nogls$internal$variance_components$att_var_2
	expect_true(is.null(av2) || is.na(av2))
	expect_true(is.finite(hd_fix_nogls$att_hat))
})

test_that("debiasedATT() returns a finite cluster-robust SE on a gls = FALSE fit (#307)", {
	db <- debiasedATT(hd_fix_nogls)
	expect_true(all(
		c(
			"att",
			"se",
			"ci_low",
			"ci_high",
			"var_reg",
			"var_weight",
			"var_means",
			"feasibility",
			"converged",
			"lambda_node"
		) %in%
			names(db)
	))
	expect_true(is.finite(db$att))
	expect_true(is.finite(db$se) && db$se > 0)
	expect_true(is.finite(db$var_reg) && db$var_reg > 0)
	expect_true(is.finite(db$var_weight) && db$var_weight > 0)
	expect_equal(db$se, sqrt(db$var_reg + db$var_weight + db$var_means))
	expect_equal(db$ci_low, db$att - stats::qnorm(0.975) * db$se)
})

test_that("debiasedATT() is deterministic on a gls = FALSE fit (#307)", {
	a <- debiasedATT(hd_fix_nogls)
	b <- debiasedATT(hd_fix_nogls)
	expect_equal(a$att, b$att)
	expect_equal(a$se, b$se)
	expect_equal(a$lambda_node, b$lambda_node)
})

test_that(".plugin_v2 equals att_var_2 (equal, unequal, two-sample cohorts) (#307)", {
	expect_equal(
		fetwfe:::.plugin_v2(hd_fix),
		hd_fix$internal$variance_components$att_var_2,
		tolerance = 1e-10
	)
	set.seed(7)
	Nq <- 24L
	Tq <- 6L
	cohort_of_unit <- c(rep(0L, 6), rep(3L, 4), rep(4L, 6), rep(5L, 8))
	eff <- c(`3` = 1.0, `4` = 2.0, `5` = -1.0)
	cv <- stats::rnorm(Nq)
	rows <- do.call(
		rbind,
		lapply(seq_len(Nq), function(i) {
			g <- cohort_of_unit[i]
			df <- data.frame(
				unit = sprintf("u%02d", i),
				year = 1:Tq,
				treat = as.integer(g > 0 & (1:Tq) >= g),
				x1 = cv[i]
			)
			te <- if (g > 0) eff[[as.character(g)]] else 0
			df$y <- 0.1 *
				(1:Tq) +
				te * df$treat +
				0.3 * cv[i] +
				stats::rnorm(Tq, 0, 0.5)
			df
		})
	)
	fit_uneq <- fetwfe(
		pdata = rows,
		time_var = "year",
		unit_var = "unit",
		treatment = "treat",
		covs = "x1",
		response = "y",
		q = 0.5,
		verbose = FALSE,
		sig_eps_sq = 0.25,
		sig_eps_c_sq = 0.1
	)
	expect_gt(max(fit_uneq$cohort_probs) - min(fit_uneq$cohort_probs), 0.05)
	expect_equal(
		fetwfe:::.plugin_v2(fit_uneq),
		fit_uneq$internal$variance_components$att_var_2,
		tolerance = 1e-10
	)
	# Two-sample (indep_counts) case via simulateData() + fetwfeWithSimulatedData().
	coefs_ic <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.6,
		eff_size = 1.5,
		seed = 7
	)
	dat_ic <- simulateData(
		coefs_ic,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 7
	)
	fit_indep <- fetwfeWithSimulatedData(dat_ic, q = 0.5)
	expect_true(isTRUE(fit_indep$indep_counts_used))
	expect_equal(
		fetwfe:::.plugin_v2(fit_indep),
		fit_indep$internal$variance_components$att_var_2,
		tolerance = 1e-10
	)
})

test_that("the att_var_2 path is byte-unchanged: supplied-var var_weight == att_var_2 (#307)", {
	db <- debiasedATT(hd_fix)
	expect_equal(db$var_weight, hd_fix$internal$variance_components$att_var_2)
})

# Both max(abs(a)) (~14.5) and lambda_c (2.3) are deliberately far from 1 so
# neither scale = max(abs(a)) nor const = lambda_c is vacuous. The riesz_lasso()
# check pins argument order and max_iter/tol pass-through.
test_that(".solve_nodewise() pins scale, N and the diagnostic contract (#366)", {
	Sig <- .psd_gram(p = 40L)
	set.seed(101)
	a <- 7 * stats::rnorm(40)

	r <- fetwfe:::.solve_nodewise(
		Sig,
		a,
		p = 40L,
		N = 25,
		lambda_c = 2.3,
		max_iter = 5000L,
		tol = 1e-9
	)

	expect_equal(
		r$lambda_node,
		lambda_node_default(p = 40L, N = 25, const = 2.3, scale = max(abs(a)))
	)
	expect_equal(
		r$v,
		riesz_lasso(Sig, a, r$lambda_node, max_iter = 5000L, tol = 1e-9)
	)
	expect_identical(r$feasibility, attr(r$v, "feasibility"))
	expect_identical(r$converged, attr(r$v, "converged"))
})

test_that(".solve_nodewise() rejects an inconsistent p (#366)", {
	Sig <- .psd_gram(p = 40L)
	set.seed(202)
	a <- stats::rnorm(40)
	expect_error(
		fetwfe:::.solve_nodewise(
			Sig,
			a,
			p = 39L,
			N = 25,
			lambda_c = 1,
			max_iter = 100L,
			tol = 1e-6
		),
		"length\\(a\\) == p"
	)

	# Without ncol(Sig) == p, riesz_lasso()'s `Sv + Sig[, j] * dv` recycles
	# instead of erroring.
	expect_error(
		fetwfe:::.solve_nodewise(
			.psd_gram(p = 41L),
			a,
			p = 40L,
			N = 25,
			lambda_c = 1,
			max_iter = 100L,
			tol = 1e-6
		),
		"ncol\\(Sig\\) == p"
	)
})
