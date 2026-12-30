# debiasedATT() / debiasedATTWithSimulatedData(): fixed-p reconstruction,
# OLS identity, fusion threading, att_var_2 reuse, and input guards.

skip_on_cran()

# Cohort-only ATT loading in theta coordinates (intercept first).
.ref_a_theta <- function(fit) {
	G <- fit$G
	Tt <- fit$T
	ti <- fit$treat_inds
	p <- length(fit$beta_hat)
	fi <- getFirstInds(G = G, T = Tt)
	sizes <- (Tt - 1):(Tt - G)
	cohort_of_treat <- rep(seq_len(G), times = sizes)
	a_beta <- numeric(p)
	for (g in seq_len(G)) {
		idx <- ti[cohort_of_treat == g]
		a_beta[idx] <- fit$cohort_probs[g] / length(idx)
	}
	A <- genFullInvFusionTransformMat(
		first_inds = fi,
		T = Tt,
		G = G,
		d = fit$d,
		num_treats = length(ti),
		fusion_structure = "cohort",
		d_inv_treat = NULL
	)
	c(0, as.numeric(crossprod(A, a_beta)))
}

.ref_debiased_att <- function(fit, dat) {
	Tt <- fit$T
	cp <- fit$cohort_probs
	a_theta <- .ref_a_theta(fit)
	X <- fit$internal$X_final
	y <- fit$internal$y_final
	th <- fit$internal$theta_hat
	n <- nrow(X)
	Xc <- sweep(X, 2L, colMeans(X))
	Sig <- crossprod(Xc) / n
	v <- solve(Sig + (1e-6 * mean(diag(Sig))) * diag(ncol(Sig)), a_theta[-1])
	r <- as.numeric((y - mean(y)) - Xc %*% th[-1])
	g <- as.numeric((Xc %*% v) * r)
	tau <- sum(a_theta * th) + mean(g)
	unit <- rep(seq_len(n / Tt), each = Tt)
	Gi <- tapply(g, unit, sum)
	se_theta_sq <- sum(Gi^2) / n^2
	pd <- dat$pdata
	N_T <- length(unique(pd[[dat$unit_var]][pd[[dat$treatment]] == 1]))
	var_weight <- sum(cp * (fit$catt_hats - fit$att_hat)^2) / N_T
	# Estimated cohort means, from the raw covariates of each cohort.
	rho <- matrix(fit$beta_hat[fit$treat_int_inds], nrow = fit$d)
	cells <- rep(seq_len(fit$G), times = (Tt - 1):(Tt - fit$G))
	start <- tapply(
		ifelse(pd[[dat$treatment]] == 1, pd[[dat$time_var]], Inf),
		pd[[dat$unit_var]],
		min
	)
	units <- pd[!duplicated(pd[[dat$unit_var]]), ]
	start <- start[as.character(units[[dat$unit_var]])]
	x <- as.matrix(units[, dat$covs])
	var_means <- 0
	for (g in seq_len(fit$G)) {
		x_g <- x[start == g + 1, , drop = FALSE]
		rho_g <- rowMeans(rho[, cells == g, drop = FALSE])
		var_means <- var_means +
			cp[[g]]^2 * sum(rho_g * (stats::cov(x_g) %*% rho_g)) / nrow(x_g)
	}
	c(att = tau, se = sqrt(se_theta_sq + var_weight + var_means))
}

.make_fit <- function(fusion_structure = "cohort", q = 0.5, seed = 7) {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.6,
		eff_size = 1.5,
		seed = seed,
		fusion_structure = fusion_structure
	)
	dat <- simulateData(
		coefs,
		N = 150,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
	# Single-sample fit (matches .ref_debiased_att()'s 1/N_T var_weight).
	dat$indep_counts <- NA
	list(
		fit = fetwfeWithSimulatedData(
			dat,
			q = q,
			fusion_structure = fusion_structure
		),
		dat = dat
	)
}

test_that("debiasedATT matches an independent reconstruction of eqs debiased.att.def and debiased.att.se (#507)", {
	f <- .make_fit("cohort")
	db <- debiasedATT(f$fit)
	ref <- .ref_debiased_att(f$fit, f$dat)
	expect_lt(abs(db$att - ref[["att"]]), 1e-10)
	expect_lt(abs(db$se - ref[["se"]]), 1e-10)
})

test_that("on a fixed-p fit debiasedATT equals the ETWFE estimate of the overall ATT on both gls routes (OLS identity, #507)", {
	mf <- .make_fit("cohort")
	dat <- mf$dat
	att_etwfe <- etwfeWithSimulatedData(dat)$att_hat
	fits <- list(
		cohort = mf$fit,
		event_study = fetwfeWithSimulatedData(
			dat,
			q = 0.5,
			fusion_structure = "event_study"
		),
		gls_false = fetwfe(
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
	)
	for (nm in names(fits)) {
		X <- fits[[nm]]$internal$X_final
		expect_lt(ncol(X), nrow(X), label = paste("p for", nm))
		expect_identical(
			qr(sweep(X, 2L, colMeans(X)))$rank,
			ncol(X),
			label = paste("centered rank for", nm)
		)
		expect_equal(
			debiasedATT(fits[[nm]])$att,
			att_etwfe,
			tolerance = 1e-4,
			info = nm
		)
	}
})

test_that("on a fixed-p fit debiasedATT's var_reg matches eq. debiased.att.se computed with an intercept column instead of centering (#507)", {
	mf <- .make_fit("cohort")
	dat <- mf$dat
	fits <- list(
		gls_true = mf$fit,
		gls_false = fetwfe(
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
	)
	for (nm in names(fits)) {
		f <- fits[[nm]]
		X <- f$internal$X_final
		y <- as.numeric(f$internal$y_final)
		expect_lt(ncol(X), nrow(X), label = paste("p for", nm))
		# Uncentered [1, X] Gram reference; tolerance absorbs the accessor's ridge.
		Z <- cbind(1, X)
		e <- as.numeric(y - Z %*% f$internal$theta_hat)
		w <- solve(crossprod(Z), .ref_a_theta(f))
		unit <- rep(seq_len(nrow(X) / f$T), each = f$T)
		ref <- sum(tapply(as.numeric(Z %*% w) * e, unit, sum)^2)
		expect_equal(
			debiasedATT(f)$var_reg / ref,
			1,
			tolerance = 1e-4,
			info = nm
		)
	}
})

test_that("debiasedATT return shape and Wald interval", {
	f <- .make_fit("cohort")
	db <- debiasedATT(f$fit, alpha = 0.05)
	expect_identical(
		names(db),
		c(
			"att",
			"se",
			"ci_low",
			"ci_high",
			"var_reg",
			"var_weight",
			"var_means"
		)
	)
	expect_true(all(vapply(
		db,
		function(x) is.numeric(x) && length(x) == 1L,
		NA
	)))
	expect_equal(db$se, sqrt(db$var_reg + db$var_weight + db$var_means))
	z <- stats::qnorm(0.975)
	expect_equal(db$ci_low, db$att - z * db$se)
	expect_equal(db$ci_high, db$att + z * db$se)
	expect_gt(db$var_reg, 0)
	expect_gte(db$var_weight, 0)
})

test_that("debiased estimate differs from the fused att_hat", {
	f <- .make_fit("cohort")
	db <- debiasedATT(f$fit)
	expect_false(isTRUE(all.equal(db$att, f$fit$att_hat)))
})

test_that("debiasedATT generalizes to event-study fits (fusion_structure threaded)", {
	# Caught via debiasedATT()'s ATT-direction identity guard on expect_no_error().
	f <- .make_fit("event_study")
	expect_identical(f$fit$fusion_structure, "event_study")
	db <- expect_no_error(debiasedATT(f$fit))
	expect_true(is.finite(db$att) && is.finite(db$se) && db$se > 0)
	expect_equal(db$se, sqrt(db$var_reg + db$var_weight + db$var_means))
	# The cohort loading would violate the identity on this fit.
	a_theta_wrong <- .ref_a_theta(f$fit)
	expect_gt(
		abs(sum(a_theta_wrong * f$fit$internal$theta_hat) - f$fit$att_hat),
		1e-6
	)
})

test_that("debiasedATT handles a custom fusion_matrix fit (#236)", {
	# Custom fusion_matrix reports fusion_structure == "cohort"; debiasedATT()'s
	# ATT-direction guard catches failure to thread internal$d_inv_treat.
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.6,
		eff_size = 1.5,
		seed = 7
	)
	dat <- simulateData(
		coefs,
		N = 150,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 7
	)
	dat$indep_counts <- NA # single-sample (no two-sample warning)
	nt <- getNumTreats(G = 3, T = 5)
	D <- diag(nt)
	D[lower.tri(D)] <- 1 # finite, invertible num_treats x num_treats
	fit_custom <- fetwfeWithSimulatedData(dat, q = 0.5, fusion_matrix = D)
	expect_false(is.null(fit_custom$internal$d_inv_treat))
	db <- expect_no_error(debiasedATT(fit_custom))
	expect_true(is.finite(db$att) && is.finite(db$se) && db$se > 0)
	expect_equal(db$se, sqrt(db$var_reg + db$var_weight + db$var_means))
})

test_that("debiasedATTWithSimulatedData matches debiasedATT on the same fit", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.6,
		eff_size = 1.5,
		seed = 11
	)
	dat <- simulateData(
		coefs,
		N = 150,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 11
	)
	dat$indep_counts <- NA # single-sample (no two-sample warning)
	w <- debiasedATTWithSimulatedData(dat, q = 0.5)
	db <- debiasedATT(fetwfeWithSimulatedData(dat, q = 0.5))
	expect_equal(w$att, db$att)
	expect_equal(w$se, db$se)
})

test_that("var_weight reuses the fit's att_var_2 (correct two-sample formula)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.6,
		eff_size = 1.5,
		seed = 7
	)
	dat <- simulateData(
		coefs,
		N = 150,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 7
	)
	fit_indep <- fetwfeWithSimulatedData(dat, q = 0.5)
	expect_true(isTRUE(fit_indep$indep_counts_used))
	db_indep <- expect_no_warning(debiasedATT(fit_indep))
	expect_equal(
		db_indep$var_weight,
		fit_indep$internal$variance_components$att_var_2
	)
	# Confirm two-sample att_var_2 differs from naive 1/N_T recompute.
	X <- fit_indep$internal$X_final
	ti <- fit_indep$treat_inds
	u <- rep(seq_len(nrow(X) / fit_indep$T), each = fit_indep$T)
	N_T <- sum(tapply(rowSums(abs(X[, ti, drop = FALSE])), u, sum) > 0)
	naive_vw <- sum(
		fit_indep$cohort_probs * (fit_indep$catt_hats - fit_indep$att_hat)^2
	) /
		N_T
	expect_false(isTRUE(all.equal(db_indep$var_weight, naive_vw)))

	dat$indep_counts <- NA
	fit_single <- fetwfeWithSimulatedData(dat, q = 0.5)
	expect_false(isTRUE(fit_single$indep_counts_used))
	db_single <- debiasedATT(fit_single)
	expect_equal(
		db_single$var_weight,
		fit_single$internal$variance_components$att_var_2
	)
})

test_that("debiasedATT input guards", {
	f <- .make_fit("cohort")

	fit_q1 <- fetwfeWithSimulatedData(f$dat, q = 1)
	expect_error(debiasedATT(fit_q1), "q < 1")

	fit_ridge <- fetwfeWithSimulatedData(f$dat, q = 0.5, add_ridge = TRUE)
	expect_error(debiasedATT(fit_ridge), "add_ridge")

	expect_error(
		debiasedATT(etwfeWithSimulatedData(f$dat)),
		"requires a fitted"
	)
	expect_error(debiasedATT(list(a = 1)), "requires a fitted")

	expect_error(debiasedATT(f$fit, alpha = 1.5), "alpha")
	expect_error(debiasedATT(f$fit, alpha = 0), "alpha")
})
