# Known-answer cross-package checks and algebraic fusion-limit tests.

skip_on_cran()

.ka528_prepare_panel <- function(df) {
	units <- unique(df$unit)
	first_treat <- vapply(
		units,
		function(u) {
			rows <- df$unit == u & df$treatment == 1
			if (any(rows)) {
				min(df$time[rows])
			} else {
				0
			}
		},
		numeric(1)
	)
	df$unit_id <- match(df$unit, units)
	df$g <- first_treat[df$unit_id]
	df$g_treat <- ifelse(df$treatment == 1, df$g, 0)
	df$treated_group <- as.numeric(df$g > 0)
	df$post_p1 <- as.numeric(df$time > min(df$time))
	df
}

# Forward cohort-fusion differences theta = D^{(2)} beta (Lemma E.1).
.ka528_cohort_difference <- function(beta, first_inds, n_k, G) {
	theta <- numeric(length(beta))
	theta[first_inds[1L]] <- beta[first_inds[1L]]
	if (n_k[1L] >= 2L) {
		for (e in seq_len(n_k[1L] - 1L)) {
			idx <- first_inds[1L] + e
			theta[idx] <- beta[idx] - beta[idx - 1L]
		}
	}
	if (G >= 2L) {
		for (k in 2:G) {
			theta[first_inds[k]] <- beta[first_inds[k]] -
				beta[first_inds[k - 1L]]
			if (n_k[k] >= 2L) {
				for (e in seq_len(n_k[k] - 1L)) {
					idx <- first_inds[k] + e
					theta[idx] <- beta[idx] - beta[idx - 1L]
				}
			}
		}
	}
	theta
}

# Muffle only did::att_gt()'s expected T = 2 Wald pre-test warning.
.ka528_did_att_gt <- function(df) {
	withCallingHandlers(
		did::att_gt(
			yname = "y",
			tname = "time",
			idname = "unit_id",
			gname = "g",
			data = df,
			control_group = "nevertreated",
			bstrap = FALSE
		),
		warning = function(w) {
			if (
				grepl(
					"No pre-treatment periods available",
					conditionMessage(w),
					fixed = TRUE
				)
			) {
				invokeRestart("muffleWarning")
			}
		}
	)
}

test_that("etwfe() matches etwfe::etwfe() and etwfe::emfx() with supplied variances", {
	skip_if_not_installed("etwfe")

	G <- 3L
	T_ <- 6L
	N <- 120L

	for (d_val in c(0L, 2L)) {
		coefs <- genCoefs(
			G = G,
			T = T_,
			d = d_val,
			density = 0.5,
			eff_size = 1.5,
			seed = 52801L + d_val
		)
		sim <- simulateData(
			coefs,
			N = N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			guarantee_rank_condition = TRUE,
			seed = 52802L + d_val
		)
		df <- .ka528_prepare_panel(sim$pdata)
		covs <- character(0)
		fml <- y ~ 0
		if (d_val > 0L) {
			df$cov1 <- df$cov1 + 2 * df$g
			df$cov2 <- df$cov2 - 1.5 * df$g
			covs <- c("cov1", "cov2")
			fml <- y ~ cov1 + cov2
		}

		e_fit <- etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = covs,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5
		)
		e_pkg <- etwfe::etwfe(
			fml = fml,
			tvar = time,
			gvar = g,
			data = df,
			cgroup = "notyet",
			vcov = ~unit,
			nthreads = 1
		)

		ct <- cohortTimeATTs(e_fit)
		expect_equal(nrow(ct), 12L)
		keys <- paste0(".Dtreat:g::", ct$cohort, ":time::", ct$time)
		pkg_cells <- unname(stats::coef(e_pkg)[keys])
		expect_false(anyNA(pkg_cells))
		expect_equal(as.numeric(ct$estimate), pkg_cells, tolerance = 1e-10)

		em_g <- as.data.frame(etwfe::emfx(e_pkg, type = "group"))
		cohorts <- as.numeric(names(e_fit$catt_hats))
		expect_length(cohorts, G)
		idx_g <- match(cohorts, em_g$g)
		expect_false(anyNA(idx_g))
		expect_equal(
			as.numeric(e_fit$catt_hats),
			as.numeric(em_g$estimate[idx_g]),
			tolerance = 1e-10
		)

		es <- eventStudy(e_fit)
		em_e <- as.data.frame(etwfe::emfx(e_pkg, type = "event"))
		idx_e <- match(es$event_time, em_e$event)
		expect_false(anyNA(idx_e))
		expect_equal(nrow(es), T_ - 1L)
		expect_equal(nrow(es), nrow(em_e))
		expect_equal(
			as.numeric(es$estimate),
			as.numeric(em_e$estimate[idx_e]),
			tolerance = 1e-10
		)

		tab <- table(df$g[df$time == min(df$time) & df$g > 0])
		w_raw <- as.numeric(tab) / sum(tab)
		idx_w <- match(as.numeric(names(tab)), em_g$g)
		expect_false(anyNA(idx_w))
		expect_length(idx_w, G)
		expect_equal(
			as.numeric(e_fit$att_hat),
			sum(w_raw * as.numeric(em_g$estimate[idx_w])),
			tolerance = 1e-10
		)
	}
})

test_that("etwfe() matches etwfe::etwfe() and etwfe::emfx() under default REML variances", {
	skip_if_not_installed("etwfe")
	# Default REML path via lme4::lmer() (exercises default call, not REML SEs).
	skip_if_not_installed("lme4")

	G <- 3L
	T_ <- 6L
	N <- 120L

	for (d_val in c(0L, 2L)) {
		coefs <- genCoefs(
			G = G,
			T = T_,
			d = d_val,
			density = 0.5,
			eff_size = 1.5,
			seed = 52805L + d_val
		)
		sim <- simulateData(
			coefs,
			N = N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			guarantee_rank_condition = TRUE,
			seed = 52806L + d_val
		)
		df <- .ka528_prepare_panel(sim$pdata)
		covs <- character(0)
		fml <- y ~ 0
		if (d_val > 0L) {
			df$cov1 <- df$cov1 + 2 * df$g
			df$cov2 <- df$cov2 - 1.5 * df$g
			covs <- c("cov1", "cov2")
			fml <- y ~ cov1 + cov2
		}

		e_fit <- etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = covs
		)
		e_pkg <- etwfe::etwfe(
			fml = fml,
			tvar = time,
			gvar = g,
			data = df,
			cgroup = "notyet",
			vcov = ~unit,
			nthreads = 1
		)

		ct <- cohortTimeATTs(e_fit)
		expect_equal(nrow(ct), 12L)
		keys <- paste0(".Dtreat:g::", ct$cohort, ":time::", ct$time)
		pkg_cells <- unname(stats::coef(e_pkg)[keys])
		expect_false(anyNA(pkg_cells))
		expect_equal(as.numeric(ct$estimate), pkg_cells, tolerance = 1e-10)

		em_g <- as.data.frame(etwfe::emfx(e_pkg, type = "group"))
		cohorts <- as.numeric(names(e_fit$catt_hats))
		expect_length(cohorts, G)
		idx_g <- match(cohorts, em_g$g)
		expect_false(anyNA(idx_g))
		expect_equal(
			as.numeric(e_fit$catt_hats),
			as.numeric(em_g$estimate[idx_g]),
			tolerance = 1e-10
		)

		es <- eventStudy(e_fit)
		em_e <- as.data.frame(etwfe::emfx(e_pkg, type = "event"))
		idx_e <- match(es$event_time, em_e$event)
		expect_false(anyNA(idx_e))
		expect_equal(nrow(es), T_ - 1L)
		expect_equal(nrow(es), nrow(em_e))
		expect_equal(
			as.numeric(es$estimate),
			as.numeric(em_e$estimate[idx_e]),
			tolerance = 1e-10
		)

		tab <- table(df$g[df$time == min(df$time) & df$g > 0])
		w_raw <- as.numeric(tab) / sum(tab)
		idx_w <- match(as.numeric(names(tab)), em_g$g)
		expect_false(anyNA(idx_w))
		expect_length(idx_w, G)
		expect_equal(
			as.numeric(e_fit$att_hat),
			sum(w_raw * as.numeric(em_g$estimate[idx_w])),
			tolerance = 1e-10
		)
	}
})

test_that("twfeCovs() matches stats::lm() without and with covariates", {
	G <- 3L
	T_ <- 6L
	N <- 120L

	for (d_val in c(0L, 2L)) {
		coefs <- genCoefs(
			G = G,
			T = T_,
			d = d_val,
			density = 0.5,
			eff_size = 1.5,
			seed = 52811L + d_val
		)
		sim <- simulateData(
			coefs,
			N = N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0,
			guarantee_rank_condition = TRUE,
			seed = 52812L + d_val
		)
		df <- .ka528_prepare_panel(sim$pdata)
		covs <- character(0)
		lm_fml <- y ~ factor(g) + factor(time) + factor(g_treat)
		if (d_val > 0L) {
			df$cov1 <- df$cov1 + 2 * df$g
			df$cov2 <- df$cov2 - 1.5 * df$g
			covs <- c("cov1", "cov2")
			lm_fml <- y ~
				factor(g) + factor(time) + cov1 + cov2 + factor(g_treat)
		}

		tw <- twfeCovs(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = covs,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0
		)
		lm_fit <- stats::lm(lm_fml, data = df)

		cohorts <- as.numeric(names(tw$catt_hats))
		expect_length(cohorts, G)
		lm_catts <- unname(
			stats::coef(lm_fit)[paste0("factor(g_treat)", cohorts)]
		)
		expect_false(anyNA(lm_catts))
		expect_equal(as.numeric(tw$catt_hats), lm_catts, tolerance = 1e-10)

		tab <- table(df$g[df$time == min(df$time) & df$g > 0])
		w_raw <- as.numeric(tab) / sum(tab)
		idx_w <- match(as.numeric(names(tab)), cohorts)
		expect_false(anyNA(idx_w))
		expect_length(idx_w, G)
		expect_equal(
			as.numeric(tw$att_hat),
			sum(w_raw * lm_catts[idx_w]),
			tolerance = 1e-10
		)

		if (d_val > 0L) {
			cov_idx <- (G + T_):(G + T_ + d_val - 1L)
			lm_covs <- unname(stats::coef(lm_fit)[covs])
			expect_false(anyNA(lm_covs))
			expect_equal(
				as.numeric(tw$beta_hat[cov_idx]),
				lm_covs,
				tolerance = 1e-10
			)
		}
	}
})

test_that("twfeCovs() matches fixest::feols() with supplied variances", {
	skip_if_not_installed("fixest")

	# twfeCovs() uses cohort + time FE + main-effect covariates (no interactions;
	# unit FE drops time-invariant covariates by collinearity).
	G <- 3L
	T_ <- 6L
	N <- 120L

	for (d_val in c(0L, 2L)) {
		coefs <- genCoefs(
			G = G,
			T = T_,
			d = d_val,
			density = 0.5,
			eff_size = 1.5,
			seed = 52815L + d_val
		)
		sim <- simulateData(
			coefs,
			N = N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0,
			guarantee_rank_condition = TRUE,
			seed = 52816L + d_val
		)
		df <- .ka528_prepare_panel(sim$pdata)
		covs <- character(0)
		fx_fml <- y ~ i(g_treat, ref = 0) | g + time
		if (d_val > 0L) {
			df$cov1 <- df$cov1 + 2 * df$g
			df$cov2 <- df$cov2 - 1.5 * df$g
			covs <- c("cov1", "cov2")
			fx_fml <- y ~ i(g_treat, ref = 0) + cov1 + cov2 | g + time
		}

		tw <- twfeCovs(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = covs,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0
		)
		fx <- fixest::feols(fx_fml, data = df, nthreads = 1)

		cohorts <- as.numeric(names(tw$catt_hats))
		expect_length(cohorts, G)
		fx_catts <- unname(stats::coef(fx)[paste0("g_treat::", cohorts)])
		expect_false(anyNA(fx_catts))
		expect_equal(as.numeric(tw$catt_hats), fx_catts, tolerance = 1e-10)

		tab <- table(df$g[df$time == min(df$time) & df$g > 0])
		w_raw <- as.numeric(tab) / sum(tab)
		idx_w <- match(as.numeric(names(tab)), cohorts)
		expect_false(anyNA(idx_w))
		expect_length(idx_w, G)
		expect_equal(
			as.numeric(tw$att_hat),
			sum(w_raw * fx_catts[idx_w]),
			tolerance = 1e-10
		)

		if (d_val > 0L) {
			cov_idx <- (G + T_):(G + T_ + d_val - 1L)
			fx_covs <- unname(stats::coef(fx)[covs])
			expect_false(anyNA(fx_covs))
			expect_equal(
				as.numeric(tw$beta_hat[cov_idx]),
				fx_covs,
				tolerance = 1e-10
			)
		}
	}
})

test_that("twfeCovs() matches fixest::feols() under default REML variances", {
	skip_if_not_installed("fixest")
	skip_if_not_installed("lme4")

	G <- 3L
	T_ <- 6L
	N <- 120L

	for (d_val in c(0L, 2L)) {
		coefs <- genCoefs(
			G = G,
			T = T_,
			d = d_val,
			density = 0.5,
			eff_size = 1.5,
			seed = 52819L + d_val
		)
		sim <- simulateData(
			coefs,
			N = N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			guarantee_rank_condition = TRUE,
			seed = 52820L + d_val
		)
		df <- .ka528_prepare_panel(sim$pdata)
		covs <- character(0)
		fx_fml <- y ~ i(g_treat, ref = 0) | g + time
		if (d_val > 0L) {
			df$cov1 <- df$cov1 + 2 * df$g
			df$cov2 <- df$cov2 - 1.5 * df$g
			covs <- c("cov1", "cov2")
			fx_fml <- y ~ i(g_treat, ref = 0) + cov1 + cov2 | g + time
		}

		tw <- twfeCovs(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = covs
		)
		fx <- fixest::feols(fx_fml, data = df, nthreads = 1)

		cohorts <- as.numeric(names(tw$catt_hats))
		expect_length(cohorts, G)
		fx_catts <- unname(stats::coef(fx)[paste0("g_treat::", cohorts)])
		expect_false(anyNA(fx_catts))
		expect_equal(as.numeric(tw$catt_hats), fx_catts, tolerance = 1e-10)

		tab <- table(df$g[df$time == min(df$time) & df$g > 0])
		w_raw <- as.numeric(tab) / sum(tab)
		idx_w <- match(as.numeric(names(tab)), cohorts)
		expect_false(anyNA(idx_w))
		expect_length(idx_w, G)
		expect_equal(
			as.numeric(tw$att_hat),
			sum(w_raw * fx_catts[idx_w]),
			tolerance = 1e-10
		)

		if (d_val > 0L) {
			cov_idx <- (G + T_):(G + T_ + d_val - 1L)
			fx_covs <- unname(stats::coef(fx)[covs])
			expect_false(anyNA(fx_covs))
			expect_equal(
				as.numeric(tw$beta_hat[cov_idx]),
				fx_covs,
				tolerance = 1e-10
			)
		}
	}
})

test_that("etwfe() at G = 1, T = 2 matches did::att_gt() with supplied variances", {
	skip_if_not_installed("did")

	coefs <- genCoefs(
		G = 1L,
		T = 2L,
		d = 0L,
		density = 1,
		eff_size = 1.5,
		seed = 52831L
	)
	sim <- simulateData(
		coefs,
		N = 80L,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = TRUE,
		seed = 52832L
	)
	df <- .ka528_prepare_panel(sim$pdata)

	e_fit <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5
	)
	did_res <- .ka528_did_att_gt(df)

	expect_length(did_res$att, 1L)
	expect_length(e_fit$catt_hats, 1L)
	expect_equal(
		as.numeric(e_fit$att_hat),
		as.numeric(did_res$att),
		tolerance = 1e-10
	)
	expect_equal(
		as.numeric(e_fit$catt_hats),
		as.numeric(did_res$att),
		tolerance = 1e-10
	)
	# SEs differ by construction because etwfe() and did::att_gt() use
	# different variance estimators.
	expect_true(is.finite(e_fit$att_se) && e_fit$att_se > 0)
	expect_true(is.finite(did_res$se) && did_res$se > 0)
})

test_that("etwfe() at G = 1, T = 2 matches did::att_gt() under default REML variances", {
	skip_if_not_installed("did")
	skip_if_not_installed("lme4")

	coefs <- genCoefs(
		G = 1L,
		T = 2L,
		d = 0L,
		density = 1,
		eff_size = 1.5,
		seed = 52833L
	)
	sim <- simulateData(
		coefs,
		N = 80L,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = TRUE,
		seed = 52834L
	)
	df <- .ka528_prepare_panel(sim$pdata)

	e_fit <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y"
	)
	did_res <- .ka528_did_att_gt(df)

	expect_length(did_res$att, 1L)
	expect_length(e_fit$catt_hats, 1L)
	expect_equal(
		as.numeric(e_fit$att_hat),
		as.numeric(did_res$att),
		tolerance = 1e-10
	)
	expect_equal(
		as.numeric(e_fit$catt_hats),
		as.numeric(did_res$att),
		tolerance = 1e-10
	)
	expect_true(is.finite(e_fit$att_se) && e_fit$att_se > 0)
	expect_true(is.finite(did_res$se) && did_res$se > 0)
})

test_that("algebraic no-fusion GLS on X_mod reproduces etwfe() and matches forward differences", {
	G <- 3L
	T_ <- 5L
	N <- 120L
	setup <- .es_setup(G = G, T = T_)
	nt <- setup$num_treats
	first_inds <- setup$first_inds
	n_k <- setup$n_k

	for (d_val in c(0L, 2L)) {
		coefs <- genCoefs(
			G = G,
			T = T_,
			d = d_val,
			density = 0.5,
			eff_size = 1.5,
			seed = 52840L + d_val
		)
		sim <- simulateData(
			coefs,
			N = N,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			guarantee_rank_condition = TRUE,
			seed = 52845L + d_val
		)
		df <- sim$pdata
		covs <- if (d_val > 0L) c("cov1", "cov2") else character(0)

		e_fit <- etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = covs,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5
		)
		p <- fetwfe:::getP(G = G, T = T_, d = d_val, num_treats = nt)
		treat_inds <- fetwfe:::getTreatInds(
			G = G,
			T = T_,
			d = d_val,
			num_treats = nt
		)
		beta_treat <- as.numeric(e_fit$beta_hat[treat_inds])

		for (fs in c("cohort", "event_study")) {
			X_mod <- fetwfe:::transformXintImproved(
				e_fit$X_final,
				N = N,
				T = T_,
				G = G,
				d = d_val,
				num_treats = nt,
				fusion_structure = fs
			)
			theta_ols <- as.numeric(
				stats::lm.fit(cbind(1, X_mod), e_fit$y_final)$coefficients[-1]
			)
			expect_length(theta_ols, p)
			expect_false(anyNA(theta_ols))
			expect_gt(max(abs(theta_ols - as.numeric(e_fit$beta_hat))), 0.1)

			expected_theta_treat <- if (fs == "cohort") {
				.ka528_cohort_difference(beta_treat, first_inds, n_k, G)
			} else {
				.es_difference(beta_treat, first_inds, n_k, G)
			}
			expect_equal(
				theta_ols[treat_inds],
				expected_theta_treat,
				tolerance = 1e-10
			)

			beta_rec <- fetwfe:::untransformCoefImproved(
				theta_ols,
				T = T_,
				G = G,
				p = p,
				d = d_val,
				num_treats = nt,
				fusion_structure = fs
			)
			expect_length(beta_rec, p)
			expect_equal(
				as.numeric(beta_rec),
				as.numeric(e_fit$beta_hat),
				tolerance = 1e-10
			)
		}
	}
})

test_that("no-fusion lambda -> 0 bridge fits reproduce etwfe() (#525)", {
	# Paper Eq. `opt.prob` and Remark `opt.prob.rmk`: as lambda -> 0, FETWFE
	# and BETWFE reduce to the unpenalized GLS ETWFE estimator
	# (Eq. `wooldridge.6.33.model`).
	for (d_val in c(0L, 2L)) {
		coefs <- genCoefs(
			G = 3L,
			T = 6L,
			d = d_val,
			density = 0.5,
			eff_size = 2,
			seed = 5L
		)
		sim <- simulateData(
			coefs,
			N = 150L,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			guarantee_rank_condition = (d_val > 0L),
			seed = 6L
		)
		e_fit <- etwfeWithSimulatedData(sim)
		b_fit <- betwfeWithSimulatedData(
			sim,
			lambda_selection = "bic",
			lambda.max = 1e-6,
			nlambda = 2L
		)

		expect_lt(abs(b_fit$att_hat - e_fit$att_hat), 5e-4)
		expect_lt(max(abs(b_fit$catt_hats - e_fit$catt_hats)), 6e-4)
		expect_lt(abs(b_fit$att_se - e_fit$att_se), 1e-5)
		expect_lt(
			max(abs(as.numeric(b_fit$beta_hat) - as.numeric(e_fit$beta_hat))),
			1e-3
		)

		for (fs in c("cohort", "event_study")) {
			f_fit <- fetwfeWithSimulatedData(
				sim,
				lambda_selection = "bic",
				lambda.max = 1e-6,
				nlambda = 2L,
				fusion_structure = fs
			)
			expect_lt(abs(f_fit$att_hat - e_fit$att_hat), 3e-4)
			expect_lt(max(abs(f_fit$catt_hats - e_fit$catt_hats)), 5e-4)
			expect_lt(abs(f_fit$att_se - e_fit$att_se), 1e-5)
			expect_lt(
				max(abs(
					as.numeric(f_fit$beta_hat) - as.numeric(e_fit$beta_hat)
				)),
				1e-3
			)
		}
	}
})

test_that("algebraic full-fusion anchor subspace reduces to pooled 3-regressor OLS and static TWFE", {
	G <- 3L
	T_ <- 5L
	N <- 120L
	d <- 0L
	nt <- fetwfe:::getNumTreats(G = G, T = T_)
	p <- fetwfe:::getP(G = G, T = T_, d = d, num_treats = nt)
	first_inds <- fetwfe:::getFirstInds(G = G, T = T_)

	# Anchor columns of D_N^{-1} blocks (Lemma E.1 and Lemma J.1).
	d1_g_inv <- fetwfe:::genBackwardsInvFusionTransformMat(G)
	expect_equal(as.numeric(d1_g_inv[, G]), rep(1, G), tolerance = 1e-12)
	d1_t_inv <- fetwfe:::genBackwardsInvFusionTransformMat(T_ - 1L)
	expect_equal(
		as.numeric(d1_t_inv[, T_ - 1L]),
		rep(1, T_ - 1L),
		tolerance = 1e-12
	)

	coefs0 <- genCoefs(
		G = G,
		T = T_,
		d = d,
		density = 0.5,
		eff_size = 1.5,
		seed = 52851L
	)
	sim0 <- simulateData(
		coefs0,
		N = N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0,
		guarantee_rank_condition = TRUE,
		seed = 52852L
	)
	df0 <- .ka528_prepare_panel(sim0$pdata)

	# sig_eps_c_sq = 0 matches OLS on the 3-regressor anchor model (GLS differs).
	e_fit <- etwfe(
		pdata = df0,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		sig_eps_sq = 1,
		sig_eps_c_sq = 0
	)
	lm_3reg <- stats::lm(y ~ treated_group + post_p1 + treatment, data = df0)
	lm_twfe <- stats::lm(y ~ factor(g) + factor(time) + treatment, data = df0)

	anchor_idx <- c(G, G + T_ - 1L, G + T_)
	tf_idx <- c(seq_len(G + T_ - 1L), G + T_)

	for (fs in c("cohort", "event_study")) {
		d2_inv <- if (fs == "cohort") {
			fetwfe:::genInvTwoWayFusionTransformMat(nt, first_inds, G)
		} else {
			fetwfe:::genInvEventStudyFusionTransformMat(nt, first_inds, G)
		}
		expect_equal(as.numeric(d2_inv[, 1L]), rep(1, nt), tolerance = 1e-12)

		X_mod <- fetwfe:::transformXintImproved(
			e_fit$X_final,
			N = N,
			T = T_,
			G = G,
			d = d,
			num_treats = nt,
			fusion_structure = fs
		)

		theta_full <- rep(0, p)
		theta_full[anchor_idx] <- as.numeric(
			stats::lm.fit(
				cbind(1, X_mod[, anchor_idx, drop = FALSE]),
				e_fit$y_final
			)$coefficients[-1]
		)
		beta_full <- fetwfe:::untransformCoefImproved(
			theta_full,
			T = T_,
			G = G,
			p = p,
			d = d,
			num_treats = nt,
			fusion_structure = fs
		)
		tau_full <- as.numeric(beta_full[(G + T_):p])
		expect_length(tau_full, nt)
		expect_false(anyNA(tau_full))
		expect_lte(diff(range(tau_full)), 1e-12)
		expect_equal(
			tau_full[1L],
			unname(stats::coef(lm_3reg)["treatment"]),
			tolerance = 1e-10
		)

		theta_tf <- rep(0, p)
		theta_tf[tf_idx] <- as.numeric(
			stats::lm.fit(
				cbind(1, X_mod[, tf_idx, drop = FALSE]),
				e_fit$y_final
			)$coefficients[-1]
		)
		beta_tf <- fetwfe:::untransformCoefImproved(
			theta_tf,
			T = T_,
			G = G,
			p = p,
			d = d,
			num_treats = nt,
			fusion_structure = fs
		)
		tau_tf <- as.numeric(beta_tf[(G + T_):p])
		expect_length(tau_tf, nt)
		expect_false(anyNA(tau_tf))
		expect_lte(diff(range(tau_tf)), 1e-12)
		expect_equal(
			tau_tf[1L],
			unname(stats::coef(lm_twfe)["treatment"]),
			tolerance = 1e-10
		)
	}
})

test_that("treatment-only full-fusion limit matches fixest::feols() static TWFE", {
	skip_if_not_installed("fixest")

	G <- 3L
	T_ <- 5L
	N <- 120L
	d <- 0L
	nt <- fetwfe:::getNumTreats(G = G, T = T_)
	p <- fetwfe:::getP(G = G, T = T_, d = d, num_treats = nt)

	coefs0 <- genCoefs(
		G = G,
		T = T_,
		d = d,
		density = 0.5,
		eff_size = 1.5,
		seed = 52853L
	)
	sim0 <- simulateData(
		coefs0,
		N = N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0,
		guarantee_rank_condition = TRUE,
		seed = 52854L
	)
	df0 <- .ka528_prepare_panel(sim0$pdata)

	e_fit <- etwfe(
		pdata = df0,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		sig_eps_sq = 1,
		sig_eps_c_sq = 0
	)
	fx_twfe <- fixest::feols(y ~ treatment | g + time, data = df0, nthreads = 1)
	fx_tau <- unname(stats::coef(fx_twfe)["treatment"])
	expect_false(is.na(fx_tau))

	tf_idx <- c(seq_len(G + T_ - 1L), G + T_)
	for (fs in c("cohort", "event_study")) {
		X_mod <- fetwfe:::transformXintImproved(
			e_fit$X_final,
			N = N,
			T = T_,
			G = G,
			d = d,
			num_treats = nt,
			fusion_structure = fs
		)
		theta_tf <- rep(0, p)
		theta_tf[tf_idx] <- as.numeric(
			stats::lm.fit(
				cbind(1, X_mod[, tf_idx, drop = FALSE]),
				e_fit$y_final
			)$coefficients[-1]
		)
		beta_tf <- fetwfe:::untransformCoefImproved(
			theta_tf,
			T = T_,
			G = G,
			p = p,
			d = d,
			num_treats = nt,
			fusion_structure = fs
		)
		tau_tf <- as.numeric(beta_tf[(G + T_):p])
		expect_length(tau_tf, nt)
		expect_false(anyNA(tau_tf))
		expect_lte(diff(range(tau_tf)), 1e-12)
		expect_equal(tau_tf[1L], fx_tau, tolerance = 1e-10)
	}
})

test_that("fetwfe() shrinks to exact zero at large lambda and recovers anchor full fusion on homogeneous DGP", {
	G <- 3L
	T_ <- 5L
	N <- 120L
	d <- 0L
	nt <- fetwfe:::getNumTreats(G = G, T = T_)
	p <- fetwfe:::getP(G = G, T = T_, d = d, num_treats = nt)
	first_inds <- fetwfe:::getFirstInds(G = G, T = T_)

	coefs0 <- genCoefs(
		G = G,
		T = T_,
		d = d,
		density = 0.5,
		eff_size = 1.5,
		seed = 52855L
	)
	sim0 <- simulateData(
		coefs0,
		N = N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0,
		guarantee_rank_condition = TRUE,
		seed = 52856L
	)
	df0 <- .ka528_prepare_panel(sim0$pdata)

	for (fs in c("cohort", "event_study")) {
		f_big <- NULL
		expect_warning(
			f_big <- fetwfe(
				pdata = df0,
				time_var = "time",
				unit_var = "unit",
				treatment = "treatment",
				response = "y",
				sig_eps_sq = 1,
				sig_eps_c_sq = 0,
				lambda.max = 1e6,
				lambda.min = 0.5,
				nlambda = 2,
				lambda_selection = "bic",
				fusion_structure = fs
			),
			"Selected lambda_star equals the smallest penalty on the grid",
			fixed = TRUE
		)
		expect_identical(f_big$att_hat, 0)
		expect_identical(as.integer(f_big$p), as.integer(p))
		expect_identical(as.numeric(f_big$beta_hat), rep(0, p))
		expect_identical(f_big$catt_df$selected, rep(FALSE, G))
	}

	df_hom <- df0
	set.seed(52857L)
	df_hom$y <- 1 +
		2 * df_hom$treated_group -
		1.5 * df_hom$post_p1 +
		3 * df_hom$treatment +
		stats::rnorm(nrow(df_hom), sd = 0.05)

	lm_hom <- stats::lm(y ~ treated_group + post_p1 + treatment, data = df_hom)
	lm_coef <- unname(stats::coef(lm_hom)["treatment"])
	expect_false(is.na(lm_coef))

	for (fs in c("cohort", "event_study")) {
		f_hom <- NULL
		expect_warning(
			f_hom <- fetwfe(
				pdata = df_hom,
				time_var = "time",
				unit_var = "unit",
				treatment = "treatment",
				response = "y",
				sig_eps_sq = 0.05^2,
				sig_eps_c_sq = 0,
				lambda.min = 1e-3,
				lambda_selection = "bic",
				fusion_structure = fs
			),
			"Selected lambda_star equals the smallest penalty on the grid",
			fixed = TRUE
		)
		D_inv <- fetwfe:::genFullInvFusionTransformMat(
			first_inds = first_inds,
			T = T_,
			G = G,
			d = d,
			num_treats = nt,
			fusion_structure = fs
		)
		theta_hom <- as.numeric(solve(D_inv, f_hom$beta_hat))
		expect_identical(
			which(abs(theta_hom) > 1e-10),
			as.integer(c(G, G + T_ - 1L, G + T_))
		)

		ct_hom <- cohortTimeATTs(f_hom)
		expect_equal(nrow(ct_hom), nt)
		expect_false(anyNA(ct_hom$estimate))
		expect_lte(diff(range(ct_hom$estimate)), 1e-10)
		expect_lte(abs(f_hom$att_hat - lm_coef), 1e-2)
	}
})
