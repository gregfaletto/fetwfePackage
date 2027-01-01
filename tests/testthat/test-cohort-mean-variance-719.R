library(testthat)
library(fetwfe)

# Variance from the estimated cohort covariate means (#719): every reported
# standard error against a plain-loop evaluation of Eqs. `omega.def`,
# `varphi.def` and `v.mu.est.def`, and the simulator's population centering.

# Sum over cohorts of phi_g' Cov(x | cohort g) phi_g / N_g, with phi_g in column
# g of `phi`.
.cmv_cov_term <- function(x, cohort_of, phi) {
	v <- 0
	for (g in seq_len(ncol(phi))) {
		units <- which(cohort_of == g)
		S_g <- stats::cov(x[units, , drop = FALSE])
		v <- v + sum(phi[, g] * (S_g %*% phi[, g])) / length(units)
	}
	v
}

# Squared-standard-error scale; one value per row of `W` (weights on the cells).
.cmv_direct <- function(fit, W) {
	N <- fit$N
	T <- fit$T
	G <- fit$G
	d <- fit$d
	ti <- fit$treat_inds
	Z <- fit$internal$X_ints
	p <- ncol(Z)
	whiten <- diag(T) -
		1 / T +
		sqrt(fit$sig_eps_sq / (fit$sig_eps_sq + T * fit$sig_eps_c_sq)) / T
	X <- Z
	for (i in seq_len(N)) {
		r <- (i - 1L) * T + seq_len(T)
		X[r, ] <- whiten %*% Z[r, ]
	}
	X <- sweep(X, 2L, colMeans(X))
	first_inds <- .cmv_first_inds(fit)
	D_inv <- diag(p)
	S <- seq_len(p)
	if (inherits(fit, "fetwfe")) {
		D_inv <- fetwfe:::genFullInvFusionTransformMat(
			first_inds = first_inds,
			T = T,
			G = G,
			d = d,
			num_treats = length(ti),
			fusion_structure = fit$fusion_structure,
			d_inv_treat = fit$internal$d_inv_treat
		)
		S <- which(fit$internal$theta_hat[-1L] != 0)
	} else if (inherits(fit, "betwfe")) {
		S <- which(fit$beta_hat != 0)
	}
	X_S <- X %*% D_inv[, S, drop = FALSE]
	units <- .cmv_units(fit)
	rho <- matrix(fit$beta_hat[fit$treat_int_inds], nrow = d)
	cell_cohort <- .cmv_cell_cohort(fit)

	vapply(
		seq_len(nrow(W)),
		function(k) {
			a <- numeric(p)
			a[ti] <- W[k, ]
			alpha <- crossprod(D_inv, a)[S]
			omega <- crossprod(X[, ti], X_S %*% solve(crossprod(X_S), alpha))
			phi <- t(rowsum(drop(omega) * t(rho), cell_cohort))
			.cmv_cov_term(units$x, units$cohort_of, phi)
		},
		numeric(1L)
	)
}

# Covariates and cohort number (0 for never treated) of each unit.
.cmv_units <- function(fit) {
	Z <- fit$internal$X_ints[seq.int(1L, fit$N * fit$T, by = fit$T), ]
	list(
		x = Z[, fit$G + fit$T - 1L + seq_len(fit$d), drop = FALSE],
		cohort_of = drop(Z[, seq_len(fit$G)] %*% seq_len(fit$G))
	)
}

.cmv_first_inds <- function(fit) {
	fetwfe:::.resolve_cohort_offsets_and_first_inds(
		fit,
		G = fit$G,
		T = fit$T
	)$first_inds
}

.cmv_cell_cohort <- function(fit) {
	bounds <- c(.cmv_first_inds(fit), length(fit$treat_inds) + 1L)
	rep(seq_len(fit$G), times = diff(bounds))
}

# Weights on the cells for each family of effects.
.cmv_weights <- function(fit) {
	co <- .cmv_cell_cohort(fit)
	event_time <- unlist(lapply(table(co), seq_len)) - 1L
	cohort <- t(vapply(
		seq_len(fit$G),
		function(g) (co == g) / sum(co == g),
		numeric(length(co))
	))
	event_study <- t(vapply(
		seq_len(max(event_time) + 1L) - 1L,
		function(e) {
			w <- (event_time == e) * fit$cohort_probs_overall[co]
			w / sum(w)
		},
		numeric(length(co))
	))
	list(
		att = matrix(fit$cohort_probs, nrow = 1L) %*% cohort,
		cohort = cohort,
		event_study = event_study,
		all_post_treatment = diag(length(co))
	)
}

# Same fit and selected set, with a negligible contribution of the cohort means.
.cmv_without <- function(fit) {
	ii <- fit$treat_int_inds
	fit$beta_hat[ii] <- 1e-9 * fit$beta_hat[ii]
	fit
}

.cmv_band_se <- function(fit, family, ...) {
	ci <- suppressMessages(suppressWarnings(
		simultaneousCIs(fit, family = family, ...)
	))$ci
	(ci$pointwise_ci_high - ci$pointwise_ci_low) / (2 * stats::qnorm(0.975))
}

.cmv_coefs <- genCoefs(
	G = 3,
	T = 5,
	d = 2,
	density = 0.4,
	eff_size = 3,
	seed = 7
)
.cmv_sim <- simulateData(
	.cmv_coefs,
	N = 150,
	sig_eps_sq = 4,
	sig_eps_c_sq = 2,
	seed = 7
)
.cmv_fit <- function(est, sim = .cmv_sim, ...) {
	suppressMessages(suppressWarnings(est(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		...
	)))
}

test_that("ATT and cohort standard errors count the estimated cohort means (#719)", {
	# Slow: nine fits.
	skip_on_cran()
	for (est in list(etwfe, betwfe, fetwfe)) {
		for (se_type in c("default", "conservative", "cluster")) {
			fit <- .cmv_fit(est, se_type = se_type)
			expect_identical(fit$se_type, se_type)
			W <- .cmv_weights(fit)
			vc <- fit$internal$variance_components
			direct <- .cmv_direct(fit, W$att)
			expect_gt(direct, 0.05 * fit$att_se^2)
			expect_equal(vc$att_var_3, direct, tolerance = 1e-8)
			expect_equal(vc$V_3, fit$N * direct, tolerance = 1e-8)

			regression <- vc$att_var_1 + direct
			expected <- if (se_type == "conservative") {
				(sqrt(regression) + sqrt(vc$att_var_2))^2
			} else {
				regression + vc$att_var_2
			}
			expect_equal(fit$att_se^2, expected, tolerance = 1e-8)

			gap <- fit$catt_df$se^2 -
				.cmv_band_se(.cmv_without(fit), "cohort")^2
			expect_equal(gap, .cmv_direct(fit, W$cohort), tolerance = 1e-6)
		}
	}
})

test_that("the term covers another fusion structure and independent cohort counts (#719)", {
	fit <- .cmv_fit(
		fetwfe,
		fusion_structure = "event_study",
		indep_counts = .cmv_sim$indep_counts,
		se_type = "conservative"
	)
	W <- .cmv_weights(fit)
	vc <- fit$internal$variance_components
	direct <- .cmv_direct(fit, W$att)
	expect_gt(direct, 0.05 * fit$att_se^2)
	expect_equal(vc$att_var_3, direct, tolerance = 1e-8)
	expect_equal(
		fit$att_se^2,
		vc$att_var_1 + vc$att_var_2 + direct,
		tolerance = 1e-8
	)
	gap <- eventStudy(fit)$se^2 - eventStudy(.cmv_without(fit))$se^2
	expect_equal(gap, .cmv_direct(fit, W$event_study), tolerance = 1e-6)

	# indep_counts also populates variance_components$att_var_3
	# and tilde_v_N consistently on etwfe() and betwfe().
	for (est in list(etwfe, betwfe)) {
		fit_ind <- .cmv_fit(est, indep_counts = .cmv_sim$indep_counts)
		W_ind <- .cmv_weights(fit_ind)
		vc_ind <- fit_ind$internal$variance_components
		direct_ind <- .cmv_direct(fit_ind, W_ind$att)
		expect_gt(direct_ind, 0.05 * fit_ind$att_se^2)
		expect_equal(vc_ind$att_var_3, direct_ind, tolerance = 1e-8)
		expect_equal(
			vc_ind$tilde_v_N,
			fit_ind$N * fit_ind$att_se^2,
			tolerance = 1e-8
		)
	}
})

test_that("accessors, bands and the bootstrap count the estimated cohort means (#719)", {
	# Slow: six fits with all their bands.
	skip_on_cran()
	for (est in list(etwfe, betwfe, fetwfe)) {
		for (se_type in c("default", "cluster")) {
			fit <- .cmv_fit(est, se_type = se_type)
			expect_identical(fit$se_type, se_type)
			without <- .cmv_without(fit)
			W <- .cmv_weights(fit)

			gap <- cohortTimeATTs(fit)$se^2 - cohortTimeATTs(without)$se^2
			expect_equal(
				gap,
				.cmv_direct(fit, W$all_post_treatment),
				tolerance = 1e-6
			)
			gap <- eventStudy(fit)$se^2 - eventStudy(without)$se^2
			expect_equal(gap, .cmv_direct(fit, W$event_study), tolerance = 1e-6)

			for (family in c("cohort", "event_study", "all_post_treatment")) {
				direct <- .cmv_direct(fit, W[[family]])
				gap <- .cmv_band_se(fit, family)^2 -
					.cmv_band_se(without, family)^2
				expect_equal(gap, direct, tolerance = 1e-6)
				gap <- .cmv_band_se(
					fit,
					family,
					method = "bootstrap",
					B = 100,
					seed = 1
				)^2 -
					.cmv_band_se(
						without,
						family,
						method = "bootstrap",
						B = 100,
						seed = 1
					)^2
				expect_equal(gap, direct, tolerance = 1e-6)
			}
		}
	}
})

test_that("conservative event-study errors keep the term under the first root (#719)", {
	# Slow: six fits.
	skip_on_cran()
	for (est in list(etwfe, betwfe, fetwfe)) {
		without <- .cmv_without(.cmv_fit(est))
		fit <- .cmv_fit(est, se_type = "conservative")
		W <- .cmv_weights(fit)$event_study
		# Custom contrasts ignore the estimated cohort shares, so this is the
		# regression part.
		v1 <- .cmv_band_se(without, "custom", contrasts = W)^2
		v2 <- pmax(eventStudy(without)$se^2 - v1, 0)
		expected <- (sqrt(v1 + .cmv_direct(fit, W)) + sqrt(v2))^2
		expect_equal(eventStudy(fit)$se^2, expected, tolerance = 1e-6)
		expect_equal(
			.cmv_band_se(fit, "event_study")^2,
			expected,
			tolerance = 1e-6
		)
	}
})

test_that("debiasedATT() counts the estimated cohort means (#719)", {
	fit <- .cmv_fit(fetwfe)
	db <- fetwfe:::debiasedATT(fit)
	W <- .cmv_weights(fit)
	units <- .cmv_units(fit)
	rho_bar <- tcrossprod(
		matrix(fit$beta_hat[fit$treat_int_inds], nrow = fit$d),
		W$cohort
	)
	expect_equal(
		db$var_means,
		.cmv_cov_term(
			units$x,
			units$cohort_of,
			sweep(rho_bar, 2L, fit$cohort_probs, "*")
		),
		tolerance = 1e-8
	)
	expect_equal(
		db$se^2,
		db$var_reg + db$var_weight + db$var_means,
		tolerance = 1e-12
	)
	boot <- fetwfe:::debiasedATT(fit, method = "bootstrap", B = 100, seed = 1)
	expect_equal(boot$se, db$se, tolerance = 1e-10)

	# debiasedATT() honors non-default fusion_structure = "event_study"
	# when untransforming theta_hat for treatment-interaction betas.
	fit_es <- .cmv_fit(fetwfe, fusion_structure = "event_study")
	db_es <- fetwfe:::debiasedATT(fit_es)
	W_es <- .cmv_weights(fit_es)
	units_es <- .cmv_units(fit_es)
	rho_bar_es <- tcrossprod(
		matrix(fit_es$beta_hat[fit_es$treat_int_inds], nrow = fit_es$d),
		W_es$cohort
	)
	expect_equal(
		db_es$var_means,
		.cmv_cov_term(
			units_es$x,
			units_es$cohort_of,
			sweep(rho_bar_es, 2L, fit_es$cohort_probs, "*")
		),
		tolerance = 1e-8
	)
})

test_that("the bootstrap critical value of debiasedATT() counts the cohort means (#719)", {
	fit <- .cmv_fit(fetwfe)
	db <- fetwfe:::debiasedATT(fit)
	n <- fit$N * fit$T
	crit <- function(psi3) {
		psi1 <- rep(n * sqrt(db$var_reg / fit$N), fit$N)
		fetwfe:::.debiased_att_wild_boot(
			fit = fit,
			psi1 = psi1,
			var_reg = db$var_reg,
			var_weight = db$var_weight,
			psi3 = psi3,
			var_means = sum(psi3^2) / n^2,
			att = db$att,
			alpha = 0.05,
			n = n,
			G = fit$G,
			T = fit$T,
			B = 4000,
			seed = 1,
			multiplier = "webb"
		)$crit
	}
	# With five equal and dominant contributions the studentized statistic
	# exceeds 2 whenever they get the same sign, in 1 of 16 draws.
	five <- replace(numeric(fit$N), 1:5, 100 * n * db$se)
	expect_gt(crit(five), 2.1)
	expect_lt(crit(NULL), 2.1)

	passed <- NULL
	testthat::with_mocked_bindings(
		fetwfe:::debiasedATT(fit, method = "bootstrap", B = 100, seed = 1),
		.debiased_att_wild_boot = function(...) {
			passed <<- list(...)
			list(crit = 2, ci_low = 0, ci_high = 0)
		},
		.package = "fetwfe"
	)
	expect_equal(sum(passed$psi3^2) / n^2, db$var_means, tolerance = 1e-12)

	# Verify psi2 (cohort-weight channel) also enters the bootstrap
	# critical value rather than being dropped after the anchor check.
	psi1_small <- rep(n * sqrt(db$var_reg / fit$N), fit$N)
	psi2_dom <- replace(numeric(fit$N), 1:5, 100 * n * db$se)
	crit_v2 <- testthat::with_mocked_bindings(
		fetwfe:::.debiased_att_wild_boot(
			fit = fit,
			psi1 = psi1_small,
			var_reg = db$var_reg,
			var_weight = sum(psi2_dom^2) / n^2,
			psi3 = NULL,
			var_means = 0,
			att = db$att,
			alpha = 0.05,
			n = n,
			G = fit$G,
			T = fit$T,
			B = 4000,
			seed = 1,
			multiplier = "webb"
		)$crit,
		.build_propensity_if = function(...) matrix(psi2_dom, ncol = 1L),
		.package = "fetwfe"
	)
	expect_gt(crit_v2, 2.1)
})

test_that("a panel with more parameters than rows gets the same term (#719)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 9,
		density = 0.2,
		eff_size = 2,
		seed = 4
	)
	sim <- simulateData(
		coefs,
		N = 30,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 4
	)
	fit <- .cmv_fit(fetwfe, sim = sim)
	expect_gt(fit$p, fit$N * fit$T)
	theta <- fetwfe:::.fit_q1_nuisance(
		fit$internal$X_final,
		as.numeric(fit$internal$y_final),
		fit$N,
		fit$T
	)
	D_inv <- fetwfe:::genFullInvFusionTransformMat(
		first_inds = .cmv_first_inds(fit),
		T = fit$T,
		G = fit$G,
		d = fit$d,
		num_treats = length(fit$treat_inds),
		fusion_structure = fit$fusion_structure,
		d_inv_treat = fit$internal$d_inv_treat
	)
	rho <- matrix((D_inv %*% theta[-1L])[fit$treat_int_inds], nrow = fit$d)
	units <- .cmv_units(fit)
	co <- .cmv_cell_cohort(fit)
	direct <- function(W) {
		apply(W, 1L, function(w) {
			phi <- t(rowsum(w * t(rho), co))
			.cmv_cov_term(units$x, units$cohort_of, phi)
		})
	}
	W <- .cmv_weights(fit)
	without <- fit
	without$internal$X_ints[, fit$treat_int_inds] <- 0
	for (family in c("cohort", "event_study", "all_post_treatment")) {
		se <- lapply(list(fit, without), function(f) {
			.cmv_band_se(f, family, method = "bootstrap", B = 50, seed = 1)
		})
		expect_equal(
			se[[1L]]^2 - se[[2L]]^2,
			direct(W[[family]]),
			tolerance = 1e-6
		)
	}
	expect_equal(
		fetwfe:::debiasedATT(fit)$var_means,
		direct(W$att),
		tolerance = 1e-6
	)
})

test_that("the term is zero without covariates (#719)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 0,
		density = 0.4,
		eff_size = 3,
		seed = 7
	)
	sim <- simulateData(
		coefs,
		N = 150,
		sig_eps_sq = 4,
		sig_eps_c_sq = 2,
		seed = 7
	)
	for (est in list(etwfe, betwfe, fetwfe)) {
		fit <- .cmv_fit(est, sim = sim)
		vc <- fit$internal$variance_components
		expect_identical(vc$att_var_3, 0)
		expect_equal(
			fit$att_se^2,
			vc$att_var_1 + vc$att_var_2,
			tolerance = 1e-12
		)
	}
	expect_identical(fetwfe:::debiasedATT(fit)$var_means, 0)
})

test_that("a cohort with one unit adds nothing to the term (#719)", {
	X_ints <- cbind(
		c(1, 0, 0, 0, 0),
		c(0, 1, 1, 0, 0),
		c(1, 0, 0, 0, 0),
		c(0, 1, 1, 0, 0),
		c(0, 0, 0, 0, 0),
		c(0, -2, 2, 0, 0)
	)
	out <- fetwfe:::.cohort_mean_if(
		X_ints = X_ints,
		beta_int = c(3, 0.5),
		treat_int_inds = 5:6,
		omega = diag(2),
		N = 5,
		T = 1,
		G = 2
	)
	expect_equal(out[, 1L], numeric(5))
	# (X_i - Xbar_g) * rho / sqrt(N_g * (N_g - 1)) in the cohort with two units.
	expect_equal(out[, 2L], c(0, -1, 1, 0, 0) / sqrt(2))
})

test_that("print() and summary() name the cohorts with one unit (#719)", {
	sim <- .cmv_sim
	pdata <- sim$pdata
	treated <- pdata[[sim$treatment]] == 1
	start <- tapply(
		pdata[[sim$time_var]][treated],
		pdata[[sim$unit_var]][treated],
		min
	)
	extra <- names(start)[start == min(start)][-1L]
	sim$pdata <- pdata[!pdata[[sim$unit_var]] %in% extra, ]
	note <- paste0("Note: only one unit in cohort\\(s\\) ", min(start), "\\. ")
	for (est in list(betwfe, fetwfe)) {
		fit <- .cmv_fit(est, sim)
		expect_gt(fit$catt_df$se[1L], 0)
		expect_output(print(fit), note)
		expect_output(print(summary(fit)), note)
	}

	expect_null(fetwfe:::.single_unit_notice_from_fit(.cmv_fit(fetwfe)))
	# Earlier-version fits without att_var_3 print a refit notice.
	fit_legacy <- fit
	fit_legacy$internal$variance_components$att_var_3 <- NULL
	expect_output(
		print(fit_legacy),
		"an earlier version of fetwfe made this fit",
		fixed = TRUE
	)
	expect_output(
		print(summary(fit_legacy)),
		"an earlier version of fetwfe made this fit",
		fixed = TRUE
	)
	fit_legacy_no_se <- fit_legacy
	fit_legacy_no_se$internal$calc_ses <- FALSE
	expect_null(fetwfe:::.single_unit_notice_from_fit(fit_legacy_no_se))
	# Legacy fits whose interactions or cohort SEs are all zero need no refit notice.
	fit_legacy_zero_int <- .cmv_fit(fetwfe)
	fit_legacy_zero_int$internal$variance_components$att_var_3 <- NULL
	fit_legacy_zero_int$beta_hat[fit_legacy_zero_int$treat_int_inds] <- 0
	expect_null(fetwfe:::.single_unit_notice_from_fit(fit_legacy_zero_int))
	fit_legacy_zero_se <- fit_legacy
	fit_legacy_zero_se$catt_df$se[] <- 0
	expect_null(fetwfe:::.single_unit_notice_from_fit(fit_legacy_zero_se))
	fit_legacy_na_se <- fit_legacy
	fit_legacy_na_se$catt_df$se[] <- 0
	fit_legacy_na_se$catt_df$se[1L] <- NA_real_
	expect_null(fetwfe:::.single_unit_notice_from_fit(fit_legacy_na_se))
	# One-unit cohort caveat still appears when all interaction betas are zero.
	fit_zero_int <- fit
	fit_zero_int$beta_hat[fit_zero_int$treat_int_inds] <- 0
	expect_match(fetwfe:::.single_unit_notice_from_fit(fit_zero_int), note)
	fit$catt_df$se[1L] <- 0
	expect_null(fetwfe:::.single_unit_notice_from_fit(fit))
	sim$covs <- character(0)
	expect_null(fetwfe:::.single_unit_notice_from_fit(.cmv_fit(fetwfe, sim)))
	# Defensive guards on stripped/mock objects (mirroring .highdim_notice_from_fit).
	expect_null(fetwfe:::.single_unit_notice_from_fit(list(
		internal = list(
			calc_ses = TRUE,
			X_ints = NULL,
			variance_components = list(att_var_3 = 0)
		),
		treat_int_inds = 1L,
		beta_hat = 1,
		G = 1L,
		T = 2L
	)))
	expect_null(fetwfe:::.single_unit_notice_from_fit(list(
		internal = list(
			calc_ses = TRUE,
			X_ints = matrix(0, 2, 1),
			variance_components = list(att_var_3 = 0)
		),
		treat_int_inds = 1L,
		beta_hat = 1,
		G = "bad",
		T = 2L
	)))
	expect_null(fetwfe:::.single_unit_notice_from_fit(list(
		internal = list(
			calc_ses = TRUE,
			X_ints = matrix(1, 2, 1),
			variance_components = list(att_var_3 = 0)
		),
		treat_int_inds = 1L,
		beta_hat = 1,
		G = 1L,
		T = "2",
		catt_df = data.frame(cohort = "2", se = 1)
	)))
	expect_null(fetwfe:::.single_unit_notice_from_fit(list(
		internal = list(
			calc_ses = TRUE,
			X_ints = matrix(1, 2, 1),
			variance_components = list(att_var_3 = 0)
		),
		treat_int_inds = 1L,
		beta_hat = "1",
		G = 1L,
		T = 2L,
		catt_df = data.frame(cohort = "2", se = 1)
	)))
})

test_that("simultaneousCIs(method = 'bootstrap') preserves #403 singular-Gram error with covariates and helper edge guards hold (#719)", {
	for (est in list(fetwfe, betwfe)) {
		fit <- .cmv_fit(est)
		sel <- if (inherits(fit, "fetwfe")) {
			which(fit$internal$theta_hat[-1L] != 0)
		} else {
			which(fit$beta_hat != 0)
		}
		expect_gte(length(sel), 2L)
		fit$internal$X_final[, sel[2L]] <- fit$internal$X_final[, sel[1L]]
		if (!inherits(fit, "fetwfe")) {
			fit$X_final <- fit$internal$X_final
		}
		expect_error(
			simultaneousCIs(
				fit,
				family = "cohort",
				method = "bootstrap",
				B = 50L,
				seed = 1L
			),
			"not invertible",
			fixed = TRUE
		)
	}

	# .cell_weight_map() handles empty/non-treatment sel_feat_inds without erroring;
	# .cohort_mean_if() handles empty treat_int_inds even when nrow(omega) == 0L.
	expect_identical(
		dim(fetwfe:::.cell_weight_map(
			X_ints = matrix(0, 4, 3),
			X_final = matrix(0, 4, 3),
			treat_inds = 3L,
			sel_feat_inds = 1L,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0,
			N = 2L,
			T = 2L
		)),
		c(1L, 0L)
	)
	expect_identical(
		dim(fetwfe:::.cohort_mean_if(
			X_ints = matrix(0, 4, 3),
			beta_int = numeric(0),
			treat_int_inds = integer(0),
			omega = matrix(0, 0L, 2L),
			N = 2L,
			T = 2L,
			G = 1L
		)),
		c(2L, 2L)
	)
})

test_that("simulateData() centers the interactions at the population means (#719)", {
	for (assignment_type in c("marginal", "multinomial")) {
		coefs <- genCoefs(
			G = 2,
			T = 4,
			d = 2,
			density = 0.6,
			eff_size = 2,
			seed = 3,
			assignment_type = assignment_type
		)
		sim <- simulateData(
			coefs,
			N = 60,
			sig_eps_sq = 1e-20,
			sig_eps_c_sq = 0,
			seed = 5
		)
		pd <- sim$pdata
		mu <- fetwfe:::.population_cohort_means(
			G = 2,
			d = 2,
			assignment_coefs = coefs$assignment_coefs,
			distribution = "gaussian"
		)
		# Coefficients: 2 cohorts, 3 periods, 2 covariates, then each pair of
		# covariates by cohort (4), by period (6), 5 cells, and by cell (10).
		b <- coefs$beta
		pair <- function(offset, k) offset + 2 * (k - 1) + 1:2
		first_inds <- fetwfe:::getFirstInds(G = 2, T = 4)
		start <- tapply(ifelse(pd$treatment == 1, pd$time, Inf), pd$unit, min)
		start <- as.numeric(start[pd$unit])
		y <- vapply(
			seq_len(nrow(pd)),
			function(r) {
				x <- as.numeric(pd[r, sim$covs])
				t <- pd$time[r]
				out <- sum(x * b[6:7])
				if (t > 1) {
					out <- out + b[1 + t] + sum(x * b[pair(11, t - 1)])
				}
				if (is.finite(start[r])) {
					g <- start[r] - 1
					out <- out + b[g] + sum(x * b[pair(7, g)])
				}
				if (t >= start[r]) {
					cell <- first_inds[g] + t - start[r]
					out <- out +
						b[17 + cell] +
						sum((x - mu[g + 1, ]) * b[pair(22, cell)])
				}
				out
			},
			numeric(1L)
		)
		expect_equal(pd$y, y - mean(y), tolerance = 1e-8)
	}

	# Verify simulateData() forwards `distribution = "uniform"` to
	# `.population_cohort_means()` rather than hardcoding `"gaussian"`.
	coefs_u <- genCoefs(
		G = 2,
		T = 3,
		d = 1,
		density = 0.5,
		eff_size = 2,
		seed = 11,
		assignment_type = "multinomial",
		assignment_strength = 1.5
	)
	seen_dist <- NULL
	orig_pop_means <- fetwfe:::.population_cohort_means
	testthat::with_mocked_bindings(
		simulateData(
			coefs_u,
			N = 40,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0,
			distribution = "uniform",
			seed = 11
		),
		.population_cohort_means = function(
			G,
			d,
			assignment_coefs,
			distribution,
			...
		) {
			seen_dist <<- distribution
			orig_pop_means(G, d, assignment_coefs, distribution, ...)
		},
		.package = "fetwfe"
	)
	expect_identical(seen_dist, "uniform")
})

test_that(".population_cohort_means() matches exact 1D integration for gaussian and uniform covariates (#719)", {
	coefs_1d <- genCoefs(
		G = 2,
		T = 3,
		d = 1,
		density = 0.5,
		eff_size = 2,
		seed = 11,
		assignment_type = "multinomial",
		assignment_strength = 1.5
	)
	exact_1d <- function(dist) {
		lo <- if (dist == "gaussian") -Inf else -sqrt(3)
		hi <- if (dist == "gaussian") Inf else sqrt(3)
		dens <- if (dist == "gaussian") {
			stats::dnorm
		} else {
			function(x) rep(1 / (2 * sqrt(3)), length(x))
		}
		vapply(
			seq_len(3L),
			function(col) {
				p_fn <- function(x) {
					fetwfe:::.compute_cohort_prob_matrix(
						matrix(x, ncol = 1L),
						coefs_1d$assignment_coefs
					)[, col] *
						dens(x)
				}
				num <- stats::integrate(function(x) x * p_fn(x), lo, hi)$value
				den <- stats::integrate(p_fn, lo, hi)$value
				num / den
			},
			numeric(1L)
		)
	}
	mu_g <- fetwfe:::.population_cohort_means(
		2L,
		1L,
		coefs_1d$assignment_coefs,
		"gaussian"
	)
	mu_u <- fetwfe:::.population_cohort_means(
		2L,
		1L,
		coefs_1d$assignment_coefs,
		"uniform"
	)
	ex_g <- exact_1d("gaussian")
	ex_u <- exact_1d("uniform")
	# Confirm the two distributions are genuinely separated (well beyond 1e-3).
	expect_gt(max(abs(ex_g - ex_u)), 0.02)
	expect_equal(as.numeric(mu_g), ex_g, tolerance = 1e-3)
	expect_equal(as.numeric(mu_u), ex_u, tolerance = 1e-3)

	# High-d chunked accumulation: d = 10 requires >= 10 primes (> 8 in 2:20)
	# and exercises multi-chunk accumulation cleanly with zero NAs.
	coefs_10d <- genCoefs(
		G = 2,
		T = 3,
		d = 10,
		density = 0.3,
		eff_size = 1,
		seed = 19,
		assignment_type = "multinomial",
		assignment_strength = 0.5
	)
	mu10 <- fetwfe:::.population_cohort_means(
		2L,
		10L,
		coefs_10d$assignment_coefs,
		"gaussian",
		M = 12000L
	)
	expect_identical(dim(mu10), c(3L, 10L))
	expect_false(anyNA(mu10))
	# Verify multi-chunk accumulation matches the exact unchunked 12,000-point lattice.
	primes10 <- c(2, 3, 5, 7, 11, 13, 17, 19, 23, 29)
	U12k <- (outer(seq_len(12000L), sqrt(primes10)) + 0.5) %% 1
	X12k <- stats::qnorm(U12k)
	X12k <- rbind(X12k, -X12k)
	probs12k <- fetwfe:::.compute_cohort_prob_matrix(
		X12k,
		coefs_10d$assignment_coefs
	)
	ref12k <- crossprod(probs12k, X12k) / colSums(probs12k)
	expect_equal(mu10, ref12k, tolerance = 1e-10)
})

test_that(".population_cohort_means() matches simulated cohorts and draws no random numbers (#719)", {
	# Slow: large simulated samples.
	skip_on_cran()
	expect_identical(
		fetwfe:::.population_cohort_means(3, 2, NULL, "gaussian"),
		matrix(0, 4, 2)
	)
	for (assignment_type in c("multinomial", "ordered")) {
		coefs <- genCoefs(
			G = 2,
			T = 3,
			d = 4,
			density = 0.5,
			eff_size = 2,
			seed = 3,
			assignment_type = assignment_type
		)
		for (distribution in c("gaussian", "uniform")) {
			means <- function(...) {
				fetwfe:::.population_cohort_means(
					2,
					4,
					coefs$assignment_coefs,
					distribution,
					...
				)
			}
			set.seed(1)
			state <- .Random.seed
			mu <- means()
			expect_identical(.Random.seed, state)
			expect_gt(max(abs(mu)), 0.1)
			expect_equal(mu, means(M = 4e5L), tolerance = 0.005)

			sim <- simulateData(
				coefs,
				N = 20000,
				sig_eps_sq = 1,
				sig_eps_c_sq = 0,
				distribution = distribution,
				seed = 1
			)
			# Rows are cohort dummies, period dummies, then covariates.
			units <- sim$X[seq.int(1L, nrow(sim$X), by = 3L), ]
			cohort <- drop(units[, 1:2] %*% 1:2)
			x_bar <- rowsum(units[, 5:8], cohort) / as.numeric(table(cohort))
			# Four standard errors of the smallest cohort's mean.
			expect_lt(max(abs(x_bar - mu)), 4 / sqrt(min(table(cohort))))
		}
	}
})

test_that("simulateData() ignores assignment_coefs when assignment_type is 'marginal' (#719)", {
	cf <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 4,
		assignment_type = "multinomial",
		assignment_strength = 1
	)
	cf$assignment_type <- "marginal"
	cf_null <- cf
	cf_null["assignment_coefs"] <- list(NULL)

	sim_with_coefs <- simulateData(
		cf,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 5
	)
	sim_without_coefs <- simulateData(
		cf_null,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 5
	)
	expect_equal(sim_with_coefs$pdata, sim_without_coefs$pdata)

	# Direct simulateDataCore() route with both arguments supplied.
	core_with <- simulateDataCore(
		beta = cf$beta,
		T = cf$T,
		G = cf$G,
		d = cf$d,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 5,
		assignment_type = "marginal",
		assignment_coefs = cf$assignment_coefs
	)
	core_without <- simulateDataCore(
		beta = cf$beta,
		T = cf$T,
		G = cf$G,
		d = cf$d,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 5,
		assignment_type = "marginal",
		assignment_coefs = NULL
	)
	expect_equal(core_with$pdata, core_without$pdata)
})

test_that(".compute_cohort_prob_matrix() ignores a 'na.rm' column name in row maxima (#719)", {
	X_named <- matrix(c(1, 1), nrow = 2, ncol = 1)
	coefs_named <- matrix(c(1000, 0), nrow = 1, ncol = 2)
	colnames(coefs_named) <- c("na.rm", "g2")
	probs_named <- fetwfe:::.compute_cohort_prob_matrix(
		X_named,
		list(
			type = "multinomial",
			coefs = coefs_named,
			interactions = NULL,
			delta = NULL
		)
	)
	expect_equal(
		unname(probs_named),
		matrix(c(0, 0, 1, 1, 0, 0), nrow = 2, ncol = 3)
	)
})
