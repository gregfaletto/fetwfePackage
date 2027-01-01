# High-dimensional (full p >= NT) simultaneousCIs() multiplier bootstrap tests
# (full-design desparsified construction, uniformly valid).
skip_on_cran()

.make_highdim_sim_fit <- function() {
	# G=3, T=5, d=22 => full p = 390 > NT = 200 at N = 40.
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 22,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	dat <- simulateData(
		coefs,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	dat$indep_counts <- NA
	fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5
	)
}

hd_fit <- .make_highdim_sim_fit()

test_that("the high-dim fixture really is full p >= NT with valid SEs", {
	expect_gte(ncol(hd_fit$internal$X_final), nrow(hd_fit$internal$X_final))
	expect_true(isTRUE(hd_fit$internal$calc_ses))
})

test_that("the bootstrap runs in the high-dim regime and returns nodewise diagnostics", {
	for (fam in c("cohort", "all_post_treatment")) {
		bo <- simultaneousCIs(
			hd_fit,
			family = fam,
			method = "bootstrap",
			B = 1000,
			seed = 1
		)
		expect_s3_class(bo, "simultaneous_cis")
		expect_identical(bo$regime, "high-dimensional")
		expect_true(all(is.finite(bo$ci$simultaneous_ci_low)))
		expect_true(all(
			c("feasibility", "converged", "lambda_node") %in% names(bo)
		))
		expect_gte(bo$critical_value, bo$pointwise_critical_value - 1e-8)
		expect_lte(bo$critical_value, bo$bonferroni_critical_value + 1e-8)
	}
})

test_that("at the default lambda_c the nodewise directions converge and are feasible", {
	bo <- simultaneousCIs(
		hd_fit,
		family = "cohort",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_true(all(bo$converged))
	expect_true(all(bo$feasibility <= bo$lambda_node * (1 + 1e-9)))
})

test_that("too-small lambda_c yields infeasible directions and warns (experimental)", {
	expect_warning(
		simultaneousCIs(
			hd_fit,
			family = "cohort",
			method = "bootstrap",
			B = 500,
			seed = 1,
			lambda_c = 0.05
		),
		"feasibility|experimental"
	)
})

test_that("high-dim bootstrap is deterministic given a seed", {
	a <- simultaneousCIs(
		hd_fit,
		family = "cohort",
		method = "bootstrap",
		B = 800,
		seed = 7
	)
	b <- simultaneousCIs(
		hd_fit,
		family = "cohort",
		method = "bootstrap",
		B = 800,
		seed = 7
	)
	expect_equal(a$critical_value, b$critical_value)
})

test_that("event_study bootstrap uses the desparsified path in the high-dim regime (#299)", {
	bo <- simultaneousCIs(
		hd_fit,
		family = "event_study",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_s3_class(bo, "simultaneous_cis")
	expect_identical(bo$regime, "high-dimensional")
	expect_true(all(
		c("feasibility", "converged", "lambda_node") %in% names(bo)
	))
	expect_true(all(is.finite(bo$ci$simultaneous_ci_low)))
})

test_that("high-dim event_study bootstrap is deterministic given a seed", {
	a <- simultaneousCIs(
		hd_fit,
		family = "event_study",
		method = "bootstrap",
		B = 800,
		seed = 11
	)
	b <- simultaneousCIs(
		hd_fit,
		family = "event_study",
		method = "bootstrap",
		B = 800,
		seed = 11
	)
	expect_equal(a$critical_value, b$critical_value)
	expect_equal(a$ci$estimate, b$ci$estimate)
	expect_equal(a$ci$simultaneous_ci_low, b$ci$simultaneous_ci_low)
})

test_that("too-small lambda_c warns for high-dim event_study (experimental)", {
	expect_warning(
		simultaneousCIs(
			hd_fit,
			family = "event_study",
			method = "bootstrap",
			B = 500,
			seed = 1,
			lambda_c = 0.05
		),
		"feasibility|experimental"
	)
})

# Cross-check against debiasedATT() (both share `.solve_nodewise()`, so this
# checks contrast mapping, q = 1 plug-in assembly, and arguments): the
# high-dim overall-ATT debiased estimate (Theorem 6.6) must match.
test_that("high-dim debiased band center equals debiasedATT()$att for the overall-ATT contrast", {
	G <- hd_fit$G
	T_ <- hd_fit$T
	treat_inds <- hd_fit$treat_inds
	num_treats <- length(treat_inds)
	cohort_probs <- hd_fit$cohort_probs
	cohort_of_treat <- rep(seq_len(G), times = (T_ - 1):(T_ - G))
	contrast <- numeric(num_treats)
	for (g in seq_len(G)) {
		idx <- which(cohort_of_treat == g)
		contrast[idx] <- cohort_probs[g] / length(idx)
	}
	expect_equal(sum(contrast), sum(cohort_probs[seq_len(G)]))
	contrast_mat <- matrix(contrast, nrow = 1L)

	sc <- simultaneousCIs(
		hd_fit,
		family = "custom",
		contrasts = contrast_mat,
		method = "bootstrap",
		B = 200,
		seed = 1
	)
	expect_identical(sc$regime, "high-dimensional")
	db <- debiasedATT(hd_fit)
	expect_equal(sc$ci$estimate, db$att, tolerance = 1e-9)

	# Direct theta-space `a_att` and `lambda_node_default()` pin bypassing
	# `.build_att_theta_direction()` and `.resolve_highdim_lambda_c()`.
	X <- hd_fit$internal$X_final
	p <- ncol(X)
	first_inds <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		hd_fit,
		G = G,
		T = T_
	)$first_inds
	a_beta_full <- numeric(p)
	a_beta_full[treat_inds] <- contrast
	A_ref <- genFullInvFusionTransformMat(
		first_inds = first_inds,
		T = T_,
		G = G,
		d = hd_fit$d,
		num_treats = num_treats,
		fusion_structure = hd_fit$fusion_structure,
		d_inv_treat = hd_fit$internal$d_inv_treat
	)
	a_att_ref <- as.numeric(crossprod(A_ref, a_beta_full))
	ln_ref <- fetwfe:::lambda_node_default(
		p = p,
		N = nrow(X) / T_,
		const = 1.0,
		scale = max(abs(a_att_ref))
	)
	expect_identical(sc$lambda_c, 1.0)
	expect_identical(db$lambda_c, 1.0)
	expect_identical(sc$lambda_c_selection, "fixed")
	expect_identical(db$lambda_c_selection, "fixed")
	expect_null(sc$lambda_cv)
	expect_null(db$lambda_cv)
	expect_equal(sc$lambda_node, ln_ref, tolerance = 1e-12)
	expect_equal(db$lambda_node, ln_ref, tolerance = 1e-12)
})

# Direct K = 2 reconstruction of the q = 1 nuisance plug-in + nodewise
# correction via riesz_lasso(), bypassing `.build_regression_if_highdim()`.
test_that("high-dim custom per-effect centers match an independent q=1 reconstruction (#303)", {
	X <- hd_fit$internal$X_final
	y <- as.numeric(hd_fit$internal$y_final)
	n <- nrow(X)
	p <- ncol(X)
	Tt <- hd_fit$T
	G <- hd_fit$G
	ti <- hd_fit$treat_inds
	nt <- length(ti)
	A <- genFullInvFusionTransformMat(
		first_inds = getFirstInds(G = G, T = Tt),
		T = Tt,
		G = G,
		d = hd_fit$d,
		num_treats = nt,
		fusion_structure = hd_fit$fusion_structure,
		d_inv_treat = hd_fit$internal$d_inv_treat
	)
	theta_q1 <- fetwfe:::.fit_q1_nuisance(X, y, n / Tt, Tt)
	resid <- as.numeric(y - theta_q1[1] - X %*% theta_q1[-1])
	Sig <- crossprod(X) / n
	C <- rbind(c(1, rep(0, nt - 1)), c(rep(0, nt - 1), 1))
	recon <- apply(C, 1, function(cc) {
		ab <- numeric(p)
		ab[ti] <- cc
		ath <- as.numeric(crossprod(A, ab))
		ln <- lambda_node_default(
			p = p,
			N = n / Tt,
			const = 1.0,
			scale = max(abs(ath))
		)
		v <- riesz_lasso(Sig, ath, ln)
		sum(ath * theta_q1[-1]) + mean((X %*% v) * resid)
	})
	sc <- simultaneousCIs(
		hd_fit,
		family = "custom",
		contrasts = C,
		method = "bootstrap",
		B = 100,
		seed = 1
	)
	expect_identical(sc$regime, "high-dimensional")
	expect_equal(sc$ci$estimate, recon, tolerance = 1e-9)
})

# Band / adjusted-p duality requires adjusted-p `t_stat` to use the debiased
# center, not the bridge estimate. Seed 56 (cv_seed = 1) has a bridge-zero
# event-study effect whose debiased band excludes zero.
test_that("high-dim event_study band/adjusted-p duality holds with the debiased center (#299)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 22,
		density = 0.5,
		eff_size = 2,
		seed = 56
	)
	dat <- simulateData(
		coefs,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 56
	)
	dat$indep_counts <- NA
	fit2 <- fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		cv_seed = 1L
	)
	expect_gte(ncol(fit2$internal$X_final), nrow(fit2$internal$X_final))
	n_sel <- sum(fit2$internal$theta_hat[-1][fit2$treat_inds] != 0)
	expect_gt(n_sel, 0L)
	expect_lt(n_sel, length(fit2$treat_inds))

	bo <- simultaneousCIs(
		fit2,
		family = "event_study",
		method = "bootstrap",
		B = 4000,
		seed = 1
	)
	expect_identical(bo$regime, "high-dimensional")
	expect_warning(
		an <- simultaneousCIs(
			fit2,
			family = "event_study",
			method = "analytic"
		),
		"no desparsified band",
		fixed = TRUE
	)
	bridge_zero <- which(abs(an$ci$estimate) < 1e-10)
	expect_gt(length(bridge_zero), 0L)
	expect_true(any(abs(bo$ci$estimate[bridge_zero]) > 1e-6))

	excl0 <- (bo$ci$simultaneous_ci_low > 0) | (bo$ci$simultaneous_ci_high < 0)
	sig <- bo$adjusted_p_values < bo$alpha
	expect_identical(excl0, sig)

	expect_true(all(bo$adjusted_p_values[bridge_zero] < 0.95))
})

# When the bridge zeroes every treatment cell at p >= NT, high-dim bootstrap
# falls through to the informative desparsified band instead of taking the
# all-zero degenerate early-exit.
test_that("high-dim all-zero-bridge bootstrap returns an INFORMATIVE band, not the degenerate one (#304)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 22,
		density = 0.5,
		eff_size = 2,
		seed = 5
	)
	dat <- simulateData(
		coefs,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 5
	)
	dat$indep_counts <- NA
	fit5 <- fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5
	)
	expect_gte(ncol(fit5$internal$X_final), nrow(fit5$internal$X_final))
	expect_true(all(fit5$internal$theta_hat[-1][fit5$treat_inds] == 0))

	# Assert no degenerate warning while tolerating orthogonal feasibility warnings.
	w <- character(0)
	bo <- withCallingHandlers(
		simultaneousCIs(
			fit5,
			family = "cohort",
			method = "bootstrap",
			B = 300,
			seed = 1
		),
		warning = function(cond) {
			w <<- c(w, conditionMessage(cond))
			invokeRestart("muffleWarning")
		}
	)
	expect_false(any(grepl("zeroed out every|degenerate", w)))
	expect_identical(bo$regime, "high-dimensional")
	expect_false(all(bo$ci$estimate == 0))
	ses <- (bo$ci$simultaneous_ci_high - bo$ci$estimate) / bo$critical_value
	expect_true(all(is.finite(ses)) && all(ses > 0))
	expect_true(any(
		bo$ci$simultaneous_ci_low != bo$ci$simultaneous_ci_high
	))

	wes <- character(0)
	boES <- withCallingHandlers(
		simultaneousCIs(
			fit5,
			family = "event_study",
			method = "bootstrap",
			B = 200,
			seed = 1
		),
		warning = function(cond) {
			wes <<- c(wes, conditionMessage(cond))
			invokeRestart("muffleWarning")
		}
	)
	expect_identical(boES$regime, "high-dimensional")
	expect_false(all(boES$ci$estimate == 0))
	expect_false(any(grepl("zeroed out every|degenerate", wes)))

	G <- fit5$G
	ti <- fit5$treat_inds
	Tt <- fit5$T
	sizes <- (Tt - 1):(Tt - G)
	cot <- rep(seq_len(G), times = sizes)
	a_beta <- numeric(length(ti))
	for (g in seq_len(G)) {
		a_beta[which(cot == g)] <- fit5$cohort_probs[g] / sum(cot == g)
	}
	sc <- simultaneousCIs(
		fit5,
		family = "custom",
		contrasts = matrix(a_beta, nrow = 1),
		method = "bootstrap",
		B = 100,
		seed = 1
	)
	db6 <- debiasedATT(fit5)
	expect_equal(sc$ci$estimate, db6$att, tolerance = 1e-9)

	# Direct theta-space `a_att` and `lambda_node_default()` pin bypassing
	# `.build_att_theta_direction()` and `.resolve_highdim_lambda_c()`.
	X6 <- fit5$internal$X_final
	p6 <- ncol(X6)
	first_inds6 <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		fit5,
		G = G,
		T = Tt
	)$first_inds
	a_beta_full6 <- numeric(p6)
	a_beta_full6[ti] <- a_beta
	A_ref6 <- genFullInvFusionTransformMat(
		first_inds = first_inds6,
		T = Tt,
		G = G,
		d = fit5$d,
		num_treats = length(ti),
		fusion_structure = fit5$fusion_structure,
		d_inv_treat = fit5$internal$d_inv_treat
	)
	a_att_ref6 <- as.numeric(crossprod(A_ref6, a_beta_full6))
	ln_ref6 <- fetwfe:::lambda_node_default(
		p = p6,
		N = nrow(X6) / Tt,
		const = 1.0,
		scale = max(abs(a_att_ref6))
	)
	expect_identical(sc$lambda_c, 1.0)
	expect_identical(db6$lambda_c, 1.0)
	expect_identical(sc$lambda_c_selection, "fixed")
	expect_identical(db6$lambda_c_selection, "fixed")
	expect_null(sc$lambda_cv)
	expect_null(db6$lambda_cv)
	expect_equal(sc$lambda_node, ln_ref6, tolerance = 1e-12)
	expect_equal(db6$lambda_node, ln_ref6, tolerance = 1e-12)
})

test_that("gls=FALSE high-dim all-zero-bridge: calc_ses=FALSE, analytic errors, bootstrap informative (#304)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 22,
		density = 0.5,
		eff_size = 2,
		seed = 6
	)
	dat <- simulateData(
		coefs,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 6
	)
	dat$indep_counts <- NA
	fitF <- fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE,
		gls = FALSE
	)
	expect_true(all(fitF$internal$theta_hat[-1][fitF$treat_inds] == 0))
	expect_false(isTRUE(fitF$internal$calc_ses))
	expect_true(is.na(fitF$att_se))
	expect_error(
		simultaneousCIs(fitF, family = "cohort", method = "analytic"),
		"calc_ses = FALSE"
	)
	wF <- character(0)
	boF <- withCallingHandlers(
		simultaneousCIs(
			fitF,
			family = "cohort",
			method = "bootstrap",
			B = 200,
			seed = 1
		),
		warning = function(cond) {
			wF <<- c(wF, conditionMessage(cond))
			invokeRestart("muffleWarning")
		}
	)
	expect_false(any(grepl("zeroed out every|degenerate", wF)))
	expect_identical(boF$regime, "high-dimensional")
	expect_false(all(boF$ci$estimate == 0))
})

# The desparsified path is fetwfe-only; non-fetwfe p >= NT fits fall back to
# the fixed-p selected-support band.
test_that("non-fetwfe (betwfe) high-dim bootstrap uses the fixed-p band, not an error (#305)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 22,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	dat <- simulateData(
		coefs,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	dat$indep_counts <- NA
	bfit <- betwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5
	)
	expect_gte(ncol(bfit$internal$X_final), nrow(bfit$internal$X_final))
	expect_true(any(bfit$beta_hat[bfit$treat_inds] != 0))

	for (fam in c("event_study", "cohort")) {
		expect_warning(
			bo <- simultaneousCIs(
				bfit,
				family = fam,
				method = "bootstrap",
				B = 200,
				seed = 1
			),
			"no desparsified band",
			fixed = TRUE
		)
		expect_s3_class(bo, "simultaneous_cis")
		expect_identical(bo$regime, "fixed-p")
		expect_false("feasibility" %in% names(bo))
		expect_true(all(is.finite(bo$ci$simultaneous_ci_low)))
		expect_true(all(is.finite(bo$ci$simultaneous_ci_high)))
	}
})

# `.solve_nodewise()` scales its penalty by max(abs(a)), so scaling the contrast
# by c must scale `lambda_node` by c.
test_that("high-dim custom-family lambda_node scales with the contrast (#366)", {
	nt <- length(hd_fit$treat_inds)
	C1 <- rbind(c(1, rep(0, nt - 1)), c(rep(0, nt - 1), 1))
	kk <- 3.5

	boot_at <- function(C) {
		simultaneousCIs(
			hd_fit,
			family = "custom",
			contrasts = C,
			method = "bootstrap",
			B = 40,
			seed = 3,
			lambda_c = 1.0 # fixed, so lambda_node moves only with the scale
		)
	}
	b1 <- boot_at(C1)
	b2 <- boot_at(kk * C1)

	expect_identical(b1$regime, "high-dimensional")
	expect_equal(b2$lambda_node, kk * b1$lambda_node, tolerance = 1e-12)
	# Guard against lambda_node == 0, which trivially passes above.
	expect_gt(min(b2$lambda_node), min(b1$lambda_node))
})
