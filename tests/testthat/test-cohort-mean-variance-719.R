library(testthat)
library(fetwfe)

# Variance from the estimated cohort covariate means (#719): every reported
# standard error against a plain-loop evaluation of Eqs. `omega.def`,
# `varphi.def` and `v.mu.est.def`, and the simulator's population centering.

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
	unit_rows <- seq.int(1L, N * T, by = T)
	cohort_of <- drop(Z[unit_rows, seq_len(G), drop = FALSE] %*% seq_len(G))
	x <- Z[unit_rows, G + T - 1L + seq_len(d), drop = FALSE]
	rho <- matrix(fit$beta_hat[fit$treat_int_inds], nrow = d)
	cell_cohort <- .cmv_cell_cohort(fit)

	vapply(
		seq_len(nrow(W)),
		function(k) {
			a <- numeric(p)
			a[ti] <- W[k, ]
			alpha <- crossprod(D_inv, a)[S]
			omega <- crossprod(X[, ti], X_S %*% solve(crossprod(X_S), alpha))
			v <- 0
			for (g in seq_len(G)) {
				cells <- which(cell_cohort == g)
				phi_g <- rho[, cells, drop = FALSE] %*% omega[cells]
				units <- which(cohort_of == g)
				v <- v +
					sum(
						phi_g * (stats::cov(x[units, , drop = FALSE]) %*% phi_g)
					) /
						length(units)
			}
			v
		},
		numeric(1L)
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
	unit_rows <- seq.int(1L, fit$N * fit$T, by = fit$T)
	Z <- fit$internal$X_ints[unit_rows, ]
	x <- Z[, fit$G + fit$T - 1L + seq_len(fit$d)]
	rho_bar <- tcrossprod(
		matrix(fit$beta_hat[fit$treat_int_inds], nrow = fit$d),
		W$cohort
	)
	direct <- 0
	for (g in seq_len(fit$G)) {
		units <- Z[, g] == 1
		direct <- direct +
			fit$cohort_probs[[g]]^2 *
				sum(rho_bar[, g] * (stats::cov(x[units, ]) %*% rho_bar[, g])) /
				sum(units)
	}
	expect_equal(db$var_means, direct, tolerance = 1e-8)
	expect_equal(
		db$se^2,
		db$var_reg + db$var_weight + db$var_means,
		tolerance = 1e-12
	)
	boot <- fetwfe:::debiasedATT(fit, method = "bootstrap", B = 100, seed = 1)
	expect_equal(boot$se, db$se, tolerance = 1e-10)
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
	unit_rows <- seq.int(1L, fit$N * fit$T, by = fit$T)
	Z <- fit$internal$X_ints[unit_rows, ]
	x <- Z[, fit$G + fit$T - 1L + seq_len(fit$d)]
	co <- .cmv_cell_cohort(fit)
	direct <- function(W) {
		apply(W, 1L, function(w) {
			v <- 0
			for (g in seq_len(fit$G)) {
				phi_g <- rho[, co == g, drop = FALSE] %*% w[co == g]
				units <- Z[, g] == 1
				v <- v +
					sum(phi_g * (stats::cov(x[units, ]) %*% phi_g)) / sum(units)
			}
			v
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
