# Fixed-p (p < NT) Omega-free debiasedATT() on gls = FALSE fits: cluster-robust
# var_reg, .plugin_v2() var_weight, q >= 1 acceptance, and REML-infeasible band.

.mk_fixedp_fit_312_cache <- new.env(parent = emptyenv())
.mk_fixedp_fit_312 <- function(gls, q = 0.5) {
	key <- paste(gls, q, sep = ":")
	if (!exists(key, envir = .mk_fixedp_fit_312_cache, inherits = FALSE)) {
		coefs <- genCoefs(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 2,
			seed = 1
		)
		dat <- simulateData(
			coefs,
			N = 60,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 1
		)
		dat$indep_counts <- NA
		args <- list(
			pdata = dat$pdata,
			time_var = dat$time_var,
			unit_var = dat$unit_var,
			treatment = dat$treatment,
			response = dat$response,
			covs = dat$covs,
			q = q,
			verbose = FALSE,
			gls = gls
		)
		if (gls) {
			args$sig_eps_sq <- 1
			args$sig_eps_c_sq <- 0.5
		}
		assign(
			key,
			do.call(fetwfe, args),
			envir = .mk_fixedp_fit_312_cache
		)
	}
	get(key, envir = .mk_fixedp_fit_312_cache, inherits = FALSE)
}

test_that("the fixed-p var_reg equals an independent unit-clustered sandwich reconstruction (#312)", {
	# Independent unit-clustered sandwich reconstruction of eq. debiased.att.se.
	f <- .mk_fixedp_fit_312(gls = FALSE, q = 0.5)
	expect_lt(ncol(f$internal$X_final), nrow(f$internal$X_final))
	db <- debiasedATT(f)
	X <- f$internal$X_final
	y <- as.numeric(f$internal$y_final)
	n <- nrow(X)
	p <- ncol(X)
	Tt <- f$T
	N <- f$N
	G <- f$G
	ti <- f$treat_inds
	A <- genFullInvFusionTransformMat(
		first_inds = getFirstInds(G = G, T = Tt),
		T = Tt,
		G = G,
		d = f$d,
		num_treats = length(ti),
		fusion_structure = f$fusion_structure,
		d_inv_treat = f$internal$d_inv_treat
	)
	sizes <- (Tt - 1):(Tt - G)
	cot <- rep(seq_len(G), times = sizes)
	a_beta <- numeric(p)
	for (g in seq_len(G)) {
		idx <- ti[cot == g]
		a_beta[idx] <- f$cohort_probs[g] / length(idx)
	}
	a_theta <- c(0, as.numeric(crossprod(A, a_beta)))
	Xc <- sweep(X, 2L, colMeans(X))
	Sig <- crossprod(Xc) / n
	v <- solve(Sig + 1e-6 * mean(diag(Sig)) * diag(p), a_theta[-1])
	th <- f$internal$theta_hat
	resid <- as.numeric((y - mean(y)) - Xc %*% th[-1])
	score <- as.numeric((Xc %*% v) * resid)
	unit <- rep(seq_len(N), each = Tt)
	var_reg_ref <- sum(tapply(score, unit, sum)^2) / n^2
	expect_equal(db$var_reg, var_reg_ref, tolerance = 1e-10)
	expect_identical(db$var_weight, fetwfe:::.plugin_v2(f))
	expect_gt(db$var_weight, 0)
	expect_equal(db$se, sqrt(db$var_reg + db$var_weight + db$var_means))
})

test_that("gls = FALSE and gls = TRUE fixed-p fits give the same point estimate (#507)", {
	# Both routes estimate the OLS functional of eq. `debiased.ols.identity`; with
	# an intercept, whitening leaves that functional unchanged on the ETWFE design.
	f0 <- .mk_fixedp_fit_312(gls = FALSE, q = 0.5)
	f1 <- .mk_fixedp_fit_312(gls = TRUE, q = 0.5)
	# The two fits differ, so the comparison is not vacuous.
	expect_false(isTRUE(all.equal(f0$att_hat, f1$att_hat)))
	d0 <- debiasedATT(f0)
	d1 <- debiasedATT(f1)
	expect_equal(d0$att, d1$att, tolerance = 1e-4)
})

test_that("the fixed-p estimate does not depend on the nuisance: gls = FALSE fits at q = 0.25, 0.5 and 1 agree (#507)", {
	f_025 <- .mk_fixedp_fit_312(gls = FALSE, q = 0.25)
	f_05 <- .mk_fixedp_fit_312(gls = FALSE, q = 0.5)
	f_1 <- .mk_fixedp_fit_312(gls = FALSE, q = 1)
	# The nuisances differ, so the comparison is not vacuous.
	expect_false(isTRUE(all.equal(f_05$att_hat, f_025$att_hat)))
	expect_false(isTRUE(all.equal(f_05$att_hat, f_1$att_hat)))
	att_05 <- debiasedATT(f_05)$att
	expect_equal(debiasedATT(f_025)$att, att_05, tolerance = 1e-4)
	expect_equal(debiasedATT(f_1)$att, att_05, tolerance = 1e-4)
})

test_that("a gls = FALSE fixed-p fit with q >= 1 is accepted (#312)", {
	# Gate keys on is.na(sig_eps_sq) (un-whitened), not q.
	f <- .mk_fixedp_fit_312(gls = FALSE, q = 1)
	expect_true(is.na(f$sig_eps_sq))
	db <- debiasedATT(f)
	expect_true(is.finite(db$att))
	expect_gt(db$se, 0)
})

test_that("a WHITENED (gls = TRUE) q >= 1 fixed-p fit still errors (the kept boundary)", {
	f <- .mk_fixedp_fit_312(gls = TRUE, q = 1)
	expect_false(isTRUE(f$internal$calc_ses))
	expect_false(is.na(f$sig_eps_sq)) # REML estimated it even at q >= 1
	expect_error(debiasedATT(f), "q < 1")
})

# Boundary band N(T - 1) <= p < NT where REML is infeasible.
.mk_band_panel_312 <- function() {
	set.seed(4)
	N <- 12L
	T <- 5L
	d <- 2L
	cohort_of_unit <- c(rep(0L, 3), rep(2L, 3), rep(3L, 3), rep(4L, 3))
	eff <- c(`2` = 1, `3` = 2.5, `4` = 4)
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
			df$y <- 0.2 *
				(1:T) +
				te * df$treat +
				0.3 * covs[i, 1] +
				stats::rnorm(T, 0, 0.5)
			df
		})
	)
}

test_that("the boundary band N(T-1) <= p < NT gets a finite SE (gls = TRUE infeasible there)", {
	panel <- .mk_band_panel_312()
	fb <- fetwfe(
		pdata = panel,
		time_var = "year",
		unit_var = "unit",
		treatment = "treat",
		covs = c("x1", "x2"),
		response = "y",
		q = 0.5,
		verbose = FALSE,
		gls = FALSE,
		lambda_selection = "bic"
	)
	p <- ncol(fb$internal$X_final)
	n <- nrow(fb$internal$X_final)
	N <- fb$N
	Tt <- fb$T
	expect_gte(p, N * (Tt - 1)) # in the band ...
	expect_lt(p, n) # ... but still fixed-p
	expect_error(
		fetwfe(
			pdata = panel,
			time_var = "year",
			unit_var = "unit",
			treatment = "treat",
			covs = c("x1", "x2"),
			response = "y",
			q = 0.5,
			verbose = FALSE,
			gls = TRUE,
			lambda_selection = "bic"
		)
	)
	db <- debiasedATT(fb)
	expect_true(is.finite(db$att))
	expect_true(is.finite(db$se) && db$se > 0)
})
