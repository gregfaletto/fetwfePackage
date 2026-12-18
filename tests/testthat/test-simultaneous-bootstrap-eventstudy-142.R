# Event-study multiplier bootstrap tests (regression + propensity channels).

skip_on_cran()

.es_boot_fit <- function(
	se_type = "cluster",
	G = 3,
	T = 5,
	d = 2,
	N = 150,
	density = 0.6,
	eff_size = 1.5,
	seed = 1,
	add_ridge = FALSE,
	q = 0.5,
	keep_indep_counts = FALSE
) {
	coefs <- genCoefs(
		G = G,
		T = T,
		d = d,
		density = density,
		eff_size = eff_size,
		seed = seed
	)
	dat <- simulateData(
		coefs,
		N = N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
	if (!keep_indep_counts) {
		dat$indep_counts <- NA
	}
	fetwfeWithSimulatedData(
		dat,
		q = q,
		se_type = se_type,
		add_ridge = add_ridge
	)
}

.es_se_from <- function(sc) {
	(sc$ci$pointwise_ci_high - sc$ci$estimate) / sc$pointwise_critical_value
}

# Rebuild .simultaneous_cis_impl() / .simultaneous_cis_bootstrap_dispatch()
# event_study state to test .build_propensity_if() directly.
.es_dispatch_state <- function(fit) {
	N <- fit$N
	T_ <- fit$T
	G <- fit$G
	p <- fit$p
	treat_inds <- fit$treat_inds
	num_treats <- length(treat_inds)
	cohort_probs_overall <- fit$cohort_probs_overall
	theta_hat_full <- fit$internal$theta_hat
	offs <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		fit,
		G = G,
		T = T_
	)
	cohort_offsets_int <- offs$cohort_offsets_int
	first_inds <- offs$first_inds
	theta_hat_slopes <- theta_hat_full[2:(p + 1)]
	sel_treat_inds_shifted <- which(theta_hat_slopes[treat_inds] != 0)
	theta_sel <- theta_hat_slopes[treat_inds][sel_treat_inds_shifted]
	d_inv_treat <- fetwfe:::.gen_inv_treat_block(
		num_treats = num_treats,
		first_inds = first_inds,
		G = G,
		fusion_structure = fit$fusion_structure,
		d_inv_treat = fit$internal$d_inv_treat
	)
	d_inv_treat_sel <- d_inv_treat[, sel_treat_inds_shifted, drop = FALSE]
	psi_tes_mat <- fetwfe:::.build_psi_tes_for_family(
		family = "event_study",
		contrasts = NULL,
		G = G,
		T = T_,
		num_treats = num_treats,
		cohort_offsets_int = cohort_offsets_int,
		first_inds = first_inds,
		cohort_probs_overall = cohort_probs_overall
	)
	K <- nrow(psi_tes_mat)
	J_list <- fetwfe:::.build_j_list_for_family(
		family = "event_study",
		K = K,
		G = G,
		T = T_,
		cohort_offsets_int = cohort_offsets_int,
		first_inds = first_inds,
		cohort_probs_overall = cohort_probs_overall,
		d_inv_treat_sel = d_inv_treat_sel
	)
	list(
		J_list = J_list,
		theta_sel = theta_sel,
		cohort_probs_overall = cohort_probs_overall,
		G = G,
		N = N,
		T = T_,
		K = K
	)
}

# Independent check: centered one-hot F_pi vs. analytic delta-method Sigma_2.
test_that(".build_propensity_if reproduces diag(Sigma_2) (the propensity anchor)", {
	fit <- .es_boot_fit(se_type = "cluster")
	st <- .es_dispatch_state(fit)
	F_pi <- fetwfe:::.build_propensity_if(
		J_list = st$J_list,
		theta_sel = st$theta_sel,
		cohort_probs_overall = st$cohort_probs_overall,
		G = st$G,
		N = st$N,
		T = st$T
	)
	expect_identical(dim(F_pi), c(st$N, st$K))
	Sigma_pi <- fetwfe:::.multinomial_cov(
		st$cohort_probs_overall[seq_len(st$G)]
	)
	Sigma_2 <- fetwfe:::.assemble_joint_cov_var2(
		J_list = st$J_list,
		theta_sel = st$theta_sel,
		Sigma_pi_hat = Sigma_pi,
		N = st$N,
		T = st$T
	)
	lhs <- colSums(F_pi^2) / (st$N * st$T)^2
	expect_equal(lhs, diag(Sigma_2), tolerance = 1e-9)
	expect_gt(max(diag(Sigma_2)), 0)
})

test_that("bootstrap event_study SEs match the analytic cluster SEs to machine precision", {
	fit <- .es_boot_fit(se_type = "cluster")
	an <- simultaneousCIs(fit, family = "event_study", method = "analytic")
	bo <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_equal(.es_se_from(bo), .es_se_from(an), tolerance = 1e-9)
})

test_that("bootstrap event_study critical value is close to the analytic qmvnorm one on the cluster fixture", {
	fit <- .es_boot_fit(se_type = "cluster")
	an <- simultaneousCIs(fit, family = "event_study", method = "analytic")
	bo <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 5000,
		seed = 1
	)
	expect_lt(abs(bo$critical_value - an$critical_value), 0.12)
})

test_that("bootstrap event_study critical value lies between pointwise and Bonferroni on the cluster fixture", {
	fit <- .es_boot_fit(se_type = "cluster")
	bo <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 4000,
		seed = 7
	)
	expect_s3_class(bo, "simultaneous_cis")
	expect_identical(bo$family, "event_study")
	expect_identical(bo$regime, "fixed-p")
	expect_gte(bo$critical_value, bo$pointwise_critical_value - 1e-8)
	expect_lte(bo$critical_value, bo$bonferroni_critical_value + 1e-8)
	expect_lt(bo$critical_value, bo$bonferroni_critical_value)
})

test_that("event_study bootstrap is deterministic given a seed and varies without one", {
	fit <- .es_boot_fit(se_type = "cluster")
	a <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 1000,
		seed = 42
	)
	b <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 1000,
		seed = 42
	)
	expect_equal(a$critical_value, b$critical_value)
	expect_equal(a$ci, b$ci)
	c2 <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 1000,
		seed = 99
	)
	expect_false(isTRUE(all.equal(a$critical_value, c2$critical_value)))
})

test_that("a seeded event_study bootstrap does not perturb the ambient RNG stream", {
	fit <- .es_boot_fit(se_type = "cluster")
	set.seed(123)
	before <- stats::runif(1)
	set.seed(123)
	invisible(simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 500,
		seed = 7
	))
	after <- stats::runif(1)
	expect_identical(before, after)
})

test_that("event_study bootstrap works across multiplier / add_ridge / se_type / indep_counts", {
	fit <- .es_boot_fit(se_type = "cluster")
	bm <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 4000,
		seed = 1,
		multiplier = "mammen"
	)
	expect_gte(bm$critical_value, bm$pointwise_critical_value - 1e-8)
	expect_lte(bm$critical_value, bm$bonferroni_critical_value + 1e-8)

	fit_r <- .es_boot_fit(se_type = "cluster", add_ridge = TRUE)
	br <- simultaneousCIs(
		fit_r,
		family = "event_study",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_s3_class(br, "simultaneous_cis")
	expect_true(all(is.finite(br$ci$simultaneous_ci_low)))

	# Bootstrap uses the empirical per-unit IF regardless of se_type.
	fit_d <- .es_boot_fit(se_type = "default")
	bd <- simultaneousCIs(
		fit_d,
		family = "event_study",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_s3_class(bd, "simultaneous_cis")
	expect_true(all(is.finite(bd$ci$simultaneous_ci_low)))

	fit_ic <- .es_boot_fit(se_type = "cluster", keep_indep_counts = TRUE)
	expect_true(isTRUE(fit_ic$indep_counts_used))
	bic <- simultaneousCIs(
		fit_ic,
		family = "event_study",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_s3_class(bic, "simultaneous_cis")
	expect_true(all(is.finite(bic$ci$simultaneous_ci_low)))
})

test_that("q >= 1 errors with the has_valid_ses stop before the event_study dispatch", {
	fit_q1 <- .es_boot_fit(se_type = "cluster", q = 1)
	expect_error(
		simultaneousCIs(
			fit_q1,
			family = "event_study",
			method = "bootstrap",
			B = 100,
			seed = 1
		),
		"calc_ses|standard errors"
	)
})

test_that("event_study bootstrap works for etwfe and betwfe", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.6,
		eff_size = 1.5,
		seed = 1
	)
	dat <- simulateData(
		coefs,
		N = 150,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	dat$indep_counts <- NA
	for (fit in list(
		etwfeWithSimulatedData(dat),
		betwfeWithSimulatedData(dat)
	)) {
		bo <- simultaneousCIs(
			fit,
			family = "event_study",
			method = "bootstrap",
			B = 1000,
			seed = 1
		)
		expect_s3_class(bo, "simultaneous_cis")
		expect_identical(bo$regime, "fixed-p")
		expect_true(all(is.finite(bo$ci$simultaneous_ci_low)))
		expect_gte(bo$critical_value, bo$pointwise_critical_value - 1e-8)
		expect_lte(bo$critical_value, bo$bonferroni_critical_value + 1e-8)
	}
})

test_that("single treated cohort (G = 1): the propensity builder is exercised and the band is graceful", {
	# G = 1 tests the nrow = G matrix guard so vapply() does not drop to a vector.
	fit <- .es_boot_fit(se_type = "cluster", G = 1, seed = 3)
	expect_equal(fit$G, 1)
	st <- .es_dispatch_state(fit)
	F_pi <- fetwfe:::.build_propensity_if(
		J_list = st$J_list,
		theta_sel = st$theta_sel,
		cohort_probs_overall = st$cohort_probs_overall,
		G = st$G,
		N = st$N,
		T = st$T
	)
	expect_identical(dim(F_pi), c(st$N, st$K))
	Sigma_pi <- fetwfe:::.multinomial_cov(
		st$cohort_probs_overall[seq_len(st$G)]
	)
	Sigma_2 <- fetwfe:::.assemble_joint_cov_var2(
		J_list = st$J_list,
		theta_sel = st$theta_sel,
		Sigma_pi_hat = Sigma_pi,
		N = st$N,
		T = st$T
	)
	expect_equal(
		colSums(F_pi^2) / (st$N * st$T)^2,
		diag(Sigma_2),
		tolerance = 1e-9
	)
	bo <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_s3_class(bo, "simultaneous_cis")
	expect_true(all(is.finite(bo$ci$simultaneous_ci_low)))
})

test_that("event_study bootstrap works with a never-treated group and with no covariates (d = 0)", {
	fit <- .es_boot_fit(se_type = "cluster", d = 0)
	bo <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_s3_class(bo, "simultaneous_cis")
	expect_identical(bo$regime, "fixed-p")
	expect_true(all(is.finite(bo$ci$simultaneous_ci_low)))
})

test_that("high-dim event_study bootstrap uses the desparsified path and returns a finite band (#299)", {
	# G = 3, T = 5, d = 22 gives full p = 390 > NT = 200 with low-dim support.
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
	hd_fit <- fetwfe(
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
	expect_gte(ncol(hd_fit$internal$X_final), nrow(hd_fit$internal$X_final))
	expect_lt(
		sum(hd_fit$internal$theta_hat[-1] != 0),
		nrow(hd_fit$internal$X_final)
	)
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
	expect_gte(bo$critical_value, bo$pointwise_critical_value - 1e-8)
	expect_lte(bo$critical_value, bo$bonferroni_critical_value + 1e-8)
})

test_that("event_study bootstrap bands attain near-nominal family-wise coverage", {
	skip_on_cran()
	G <- 3L
	T_ <- 5L
	d_ <- 1L
	N_ <- 200L
	nsim <- 40L
	coefs <- genCoefs(
		G = G,
		T = T_,
		d = d_,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	num_treats <- getNumTreats(G = G, T = T_)
	treat_inds_truth <- getTreatInds(
		G = G,
		T = T_,
		d = d_,
		num_treats = num_treats
	)
	tes_truth <- coefs$beta[treat_inds_truth]
	first_inds_truth <- getFirstInds(G = G, T = T_)
	event_times <- 0:(T_ - 2L)

	covered <- logical(nsim)
	for (s in seq_len(nsim)) {
		dat <- simulateData(
			coefs,
			N = N_,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 100L + s
		)
		dat$indep_counts <- NA
		fit <- fetwfeWithSimulatedData(dat, q = 0.5, se_type = "cluster")
		bo <- simultaneousCIs(
			fit,
			family = "event_study",
			method = "bootstrap",
			B = 400,
			seed = 1
		)
		# Pool true per-cell effects with estimated cohort probabilities at e.
		cpo <- fit$cohort_probs_overall
		offs <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
			fit,
			G = G,
			T = T_
		)
		coh_off <- offs$cohort_offsets_int
		truth_e <- numeric(length(event_times))
		for (kk in seq_along(event_times)) {
			e <- event_times[kk]
			V_e <- which(coh_off <= T_ - e)
			weights_Ve <- cpo[V_e] / sum(cpo[V_e])
			truth_e[kk] <- sum(
				weights_Ve * tes_truth[first_inds_truth[V_e] + e]
			)
		}
		covered[s] <- all(
			truth_e >= bo$ci$simultaneous_ci_low &
				truth_e <= bo$ci$simultaneous_ci_high
		)
	}
	expect_gt(mean(covered), 0.80)
})
