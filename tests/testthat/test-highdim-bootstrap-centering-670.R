# Centering of per-unit regression influence functions in
# `.simultaneous_bootstrap_crit()` (#670): shift invariance, centered
# studentization, constant-column degeneracy, uncentered SE preservation,
# fixed-p invariance, and high-dimensional cohort / event_study calibration.

.make_boot_crit_ref <- function(
	F_num,
	F_scale,
	F_pi = NULL,
	alpha,
	B,
	multiplier,
	seed
) {
	N <- nrow(F_num)
	sd_k <- sqrt(
		colSums(F_scale^2) + if (is.null(F_pi)) 0 else colSums(F_pi^2)
	)
	draws <- fetwfe:::.with_preserved_rng(seed, {
		Xi <- fetwfe:::.draw_multipliers(N, B, multiplier)
		Eta <- if (is.null(F_pi)) {
			NULL
		} else {
			fetwfe:::.draw_multipliers(nrow(F_pi), B, multiplier)
		}
		list(Xi = Xi, Eta = Eta)
	})
	G <- crossprod(F_num, draws$Xi)
	if (!is.null(F_pi)) {
		G <- G + crossprod(F_pi, draws$Eta)
	}
	boot_max <- apply(abs(G) / sd_k, 2, max)
	crit <- max(
		stats::quantile(boot_max, probs = 1 - alpha, names = FALSE, type = 7),
		stats::qnorm(1 - alpha / 2)
	)
	list(crit = crit, boot_max = boot_max)
}

test_that("multiplier bootstrap crit/boot_max are shift-invariant and centered-studentized while ses stays uncentered (#670)", {
	N <- 60L
	K <- 3L
	T_ <- 5L
	n <- N * T_
	alpha <- 0.05
	B <- 200L
	seed <- 1L
	var_ref <- 1e-6
	w2 <- rep(1, K)

	set.seed(42)
	Z <- matrix(stats::rnorm(N * K), nrow = N, ncol = K)
	F0 <- Z - rep(colMeans(Z), each = N)
	F_shift_unif <- F0 + rep(c(2, 2, 2), each = N)
	F_shift_nonunif <- F0 + rep(c(2, -1.5, 3), each = N)

	Z_pi <- matrix(stats::rnorm(N * K, sd = 0.6), nrow = N, ncol = K)
	F_pi_mat <- Z_pi - rep(colMeans(Z_pi), each = N)

	for (mult in c("rademacher", "mammen", "webb")) {
		# Single-channel (F_pi_mat = NULL)
		r0 <- fetwfe:::.simultaneous_bootstrap_crit(
			F0,
			F_pi_mat = NULL,
			n = n,
			alpha = alpha,
			B = B,
			var_ref = var_ref,
			w2 = w2,
			multiplier = mult,
			seed = seed
		)
		ref_1ch <- .make_boot_crit_ref(
			F0,
			F0,
			F_pi = NULL,
			alpha = alpha,
			B = B,
			multiplier = mult,
			seed = seed
		)

		for (F_shift in list(F_shift_unif, F_shift_nonunif)) {
			rS <- fetwfe:::.simultaneous_bootstrap_crit(
				F_shift,
				F_pi_mat = NULL,
				n = n,
				alpha = alpha,
				B = B,
				var_ref = var_ref,
				w2 = w2,
				multiplier = mult,
				seed = seed
			)
			expect_equal(rS$crit, r0$crit, tolerance = 1e-12)
			expect_equal(rS$boot_max, r0$boot_max, tolerance = 1e-12)
			expect_identical(rS$nondeg, r0$nondeg)
			expect_equal(rS$boot_max, ref_1ch$boot_max, tolerance = 1e-12)
			expect_equal(
				rS$ses,
				sqrt((N / (N - 1)) * colSums(F_shift^2) / n^2),
				tolerance = 1e-12
			)
			expect_true(all(rS$ses > r0$ses + 1e-4))
		}

		# Two-channel (mean-zero F_pi_mat)
		r0_2 <- fetwfe:::.simultaneous_bootstrap_crit(
			F0,
			F_pi_mat = F_pi_mat,
			n = n,
			alpha = alpha,
			B = B,
			var_ref = var_ref,
			w2 = w2,
			multiplier = mult,
			seed = seed
		)
		rS_2 <- fetwfe:::.simultaneous_bootstrap_crit(
			F_shift_nonunif,
			F_pi_mat = F_pi_mat,
			n = n,
			alpha = alpha,
			B = B,
			var_ref = var_ref,
			w2 = w2,
			multiplier = mult,
			seed = seed
		)
		ref_2ch <- .make_boot_crit_ref(
			F0,
			F0,
			F_pi = F_pi_mat,
			alpha = alpha,
			B = B,
			multiplier = mult,
			seed = seed
		)
		expect_equal(rS_2$crit, r0_2$crit, tolerance = 1e-12)
		expect_equal(rS_2$boot_max, r0_2$boot_max, tolerance = 1e-12)
		expect_identical(rS_2$nondeg, r0_2$nondeg)
		expect_equal(rS_2$boot_max, ref_2ch$boot_max, tolerance = 1e-12)
		expect_equal(
			rS_2$ses,
			sqrt(
				((N / (N - 1)) *
					colSums(F_shift_nonunif^2) +
					colSums(F_pi_mat^2)) /
					n^2
			),
			tolerance = 1e-12
		)
		expect_true(all(rS_2$ses > r0_2$ses + 1e-4))
	}
})

test_that("constant nonzero columns are flagged degenerate on centered sums unless propensity variance is positive (#670)", {
	N <- 60L
	K <- 3L
	T_ <- 5L
	n <- N * T_
	alpha <- 0.05
	B <- 200L
	seed <- 1L
	var_ref <- 1e-6
	w2 <- rep(1, K)

	set.seed(42)
	Z <- matrix(stats::rnorm(N * K), nrow = N, ncol = K)
	F0 <- Z - rep(colMeans(Z), each = N)
	F_const <- cbind(F0[, 1:2], rep(5.0, N))
	F_zero <- cbind(F0[, 1:2], rep(0.0, N))

	rc <- fetwfe:::.simultaneous_bootstrap_crit(
		F_const,
		F_pi_mat = NULL,
		n = n,
		alpha = alpha,
		B = B,
		var_ref = var_ref,
		w2 = w2,
		seed = seed
	)
	r_two <- fetwfe:::.simultaneous_bootstrap_crit(
		F0[, 1:2],
		F_pi_mat = NULL,
		n = n,
		alpha = alpha,
		B = B,
		var_ref = var_ref,
		w2 = w2[1:2],
		seed = seed
	)
	expect_identical(rc$nondeg, c(TRUE, TRUE, FALSE))
	expect_true(is.finite(rc$crit))
	expect_length(rc$boot_max, B)
	expect_true(all(is.finite(rc$boot_max)))
	expect_equal(rc$crit, r_two$crit, tolerance = 1e-12)

	# All-constant nonzero matrix: every effect degenerate, pointwise quantile, no warnings.
	r_all <- expect_no_warning(
		fetwfe:::.simultaneous_bootstrap_crit(
			matrix(5.0, nrow = N, ncol = K),
			F_pi_mat = NULL,
			n = n,
			alpha = alpha,
			B = B,
			var_ref = var_ref,
			w2 = w2,
			seed = seed
		)
	)
	expect_identical(r_all$nondeg, c(FALSE, FALSE, FALSE))
	expect_equal(r_all$crit, stats::qnorm(1 - alpha / 2), tolerance = 1e-12)
	expect_null(r_all$boot_max)

	# Constant nonzero regression column paired with non-degenerate propensity column.
	Z_pi <- matrix(stats::rnorm(N * K, sd = 0.6), nrow = N, ncol = K)
	F_pi_mat <- Z_pi - rep(colMeans(Z_pi), each = N)
	r_prop <- fetwfe:::.simultaneous_bootstrap_crit(
		F_const,
		F_pi_mat = F_pi_mat,
		n = n,
		alpha = alpha,
		B = B,
		var_ref = var_ref,
		w2 = w2,
		seed = seed
	)
	r_zero <- fetwfe:::.simultaneous_bootstrap_crit(
		F_zero,
		F_pi_mat = F_pi_mat,
		n = n,
		alpha = alpha,
		B = B,
		var_ref = var_ref,
		w2 = w2,
		seed = seed
	)
	expect_identical(r_prop$nondeg, c(TRUE, TRUE, TRUE))
	expect_length(r_prop$boot_max, B)
	expect_true(is.finite(r_prop$crit))
	expect_true(all(is.finite(r_prop$boot_max)))
	expect_equal(r_prop$crit, r_zero$crit, tolerance = 1e-12)
	expect_equal(r_prop$boot_max, r_zero$boot_max, tolerance = 1e-12)
})

test_that("fixed-p fits have mean-zero regression IFs and match uncentered bootstrap reference (#670)", {
	coefs_fp <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 7
	)
	sim_fp <- simulateData(
		coefs_fp,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 7
	)
	fit_fp <- fetwfeWithSimulatedData(sim_fp)
	expect_lt(ncol(fit_fp$internal$X_final), nrow(fit_fp$internal$X_final))

	X <- fit_fp$internal$X_final
	y <- as.numeric(fit_fp$internal$y_final)
	N <- fit_fp$N
	T_ <- fit_fp$T
	G <- fit_fp$G
	ti <- fit_fp$treat_inds
	nt <- length(ti)
	offs <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		fit_fp,
		G = G,
		T = T_
	)
	sel <- fetwfe:::.resolve_selected_support(
		fit_fp,
		treat_inds = ti,
		num_treats = nt,
		first_inds = offs$first_inds,
		G = G,
		beta_hat = NULL,
		tes = NULL
	)
	X_sel <- X[, sel$sel_feat_inds, drop = FALSE]
	treat_pos <- match(ti[sel$sel_treat_inds_shifted], sel$sel_feat_inds)
	B <- 200L
	seed <- 1L
	alpha <- 0.05

	# Cohort family (no propensity channel)
	psi_coh <- fetwfe:::.build_psi_tes_for_family(
		family = "cohort",
		contrasts = NULL,
		G = G,
		T = T_,
		num_treats = nt,
		cohort_offsets_int = offs$cohort_offsets_int,
		first_inds = offs$first_inds,
		cohort_probs_overall = fit_fp$cohort_probs_overall
	)
	Psi_coh_sel <- psi_coh %*% sel$d_inv_treat_sel
	Psi_coh_full <- matrix(0, length(sel$sel_feat_inds), nrow(psi_coh))
	Psi_coh_full[treat_pos, ] <- t(Psi_coh_sel)
	F_coh <- fetwfe:::.build_regression_if(X_sel, y, N, T_, Psi_coh_full)
	expect_lt(max(abs(colMeans(F_coh))), 1e-12)

	sc_coh <- simultaneousCIs(
		fit_fp,
		family = "cohort",
		method = "bootstrap",
		B = B,
		seed = seed
	)
	mean_if <- fetwfe:::.fit_mean_if(fit_fp, sel$sel_feat_inds)
	ref_coh <- .make_boot_crit_ref(
		F_coh,
		F_coh,
		F_pi = N * T_ * mean_if %*% t(Psi_coh_sel),
		alpha = alpha,
		B = B,
		multiplier = "rademacher",
		seed = seed
	)
	expect_equal(sc_coh$critical_value, ref_coh$crit, tolerance = 1e-10)

	# Event-study family (propensity channel)
	psi_es <- fetwfe:::.build_psi_tes_for_family(
		family = "event_study",
		contrasts = NULL,
		G = G,
		T = T_,
		num_treats = nt,
		cohort_offsets_int = offs$cohort_offsets_int,
		first_inds = offs$first_inds,
		cohort_probs_overall = fit_fp$cohort_probs_overall
	)
	K_es <- nrow(psi_es)
	Psi_es_sel <- psi_es %*% sel$d_inv_treat_sel
	Psi_es_full <- matrix(0, length(sel$sel_feat_inds), K_es)
	Psi_es_full[treat_pos, ] <- t(Psi_es_sel)
	F_es <- fetwfe:::.build_regression_if(X_sel, y, N, T_, Psi_es_full)
	expect_lt(max(abs(colMeans(F_es))), 1e-12)

	J_list <- fetwfe:::.build_j_list_for_family(
		family = "event_study",
		K = K_es,
		G = G,
		T = T_,
		cohort_offsets_int = offs$cohort_offsets_int,
		first_inds = offs$first_inds,
		cohort_probs_overall = fit_fp$cohort_probs_overall,
		d_inv_treat_sel = sel$d_inv_treat_sel
	)
	F_pi_es <- fetwfe:::.build_propensity_if(
		J_list = J_list,
		theta_sel = sel$theta_sel,
		cohort_probs_overall = fit_fp$cohort_probs_overall,
		G = G,
		N = N,
		T = T_
	)
	sc_es <- simultaneousCIs(
		fit_fp,
		family = "event_study",
		method = "bootstrap",
		B = B,
		seed = seed
	)
	ref_es <- .make_boot_crit_ref(
		F_es,
		F_es,
		F_pi = rbind(F_pi_es, N * T_ * mean_if %*% t(Psi_es_sel)),
		alpha = alpha,
		B = B,
		multiplier = "rademacher",
		seed = seed
	)
	expect_equal(sc_es$critical_value, ref_es$crit, tolerance = 1e-10)
})

test_that("high-dimensional cohort and event_study bootstrap bands match centered sup-t and preserve uncentered SEs (#670)", {
	coefs_hd <- genCoefs(
		G = 3,
		T = 5,
		d = 15,
		density = 0.08,
		eff_size = 6,
		seed = 11
	)
	sim_hd <- simulateData(
		coefs_hd,
		N = 30,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 3016
	)
	fit_hd <- fetwfeWithSimulatedData(sim_hd)

	X <- fit_hd$internal$X_final
	y <- as.numeric(fit_hd$internal$y_final)
	N <- fit_hd$N
	T_ <- fit_hd$T
	G <- fit_hd$G
	n <- N * T_
	p <- ncol(X)
	expect_gt(p, n)

	ti <- fit_hd$treat_inds
	nt <- length(ti)
	offs <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		fit_hd,
		G = G,
		T = T_
	)
	A <- genFullInvFusionTransformMat(
		first_inds = offs$first_inds,
		T = T_,
		G = G,
		d = fit_hd$d,
		num_treats = nt,
		fusion_structure = fit_hd$fusion_structure,
		d_inv_treat = fit_hd$internal$d_inv_treat
	)
	theta_q1 <- fetwfe:::.fit_q1_nuisance(X, y[seq_len(n)], N, T_)
	resid_q1 <- as.numeric(y[seq_len(n)] - theta_q1[1] - X %*% theta_q1[-1])
	Sig_hd <- crossprod(X) / n
	# Rows of the estimated cohort means for contrasts `psi` on the cells.
	mean_rows <- function(psi) {
		int <- fit_hd$treat_int_inds
		n *
			fetwfe:::.cohort_mean_if(
				X_ints = fit_hd$internal$X_ints,
				beta_int = as.numeric(A[int, ] %*% theta_q1[-1]),
				treat_int_inds = int,
				omega = t(psi),
				N = N,
				T = T_,
				G = G
			)
	}
	B <- 400L
	seed <- 1L
	alpha <- 0.05

	# --- Cohort family ---
	sc_cohort <- simultaneousCIs(
		fit_hd,
		family = "cohort",
		method = "bootstrap",
		B = B,
		seed = seed
	)
	psi_coh <- fetwfe:::.build_psi_tes_for_family(
		family = "cohort",
		contrasts = NULL,
		G = G,
		T = T_,
		num_treats = nt,
		cohort_offsets_int = offs$cohort_offsets_int,
		first_inds = offs$first_inds,
		cohort_probs_overall = fit_hd$cohort_probs_overall
	)
	a_beta_coh <- matrix(0, p, nrow(psi_coh))
	a_beta_coh[ti, ] <- t(psi_coh)
	targets_coh <- crossprod(A, a_beta_coh)
	F_hd <- fetwfe:::.build_regression_if_highdim(
		X,
		resid_q1,
		N,
		T_,
		targets_coh,
		Sig = Sig_hd
	)
	expect_gt(max(abs(colMeans(F_hd))), 1e-2)

	F_hd_c <- F_hd - rep(colMeans(F_hd), each = N)
	F_mu_coh <- mean_rows(psi_coh)
	crit_coh_v2 <- .make_boot_crit_ref(
		F_hd_c,
		F_hd_c,
		F_pi = F_mu_coh,
		alpha = alpha,
		B = B,
		multiplier = "rademacher",
		seed = seed
	)$crit
	crit_coh_v0 <- .make_boot_crit_ref(
		F_hd,
		F_hd,
		F_pi = F_mu_coh,
		alpha = alpha,
		B = B,
		multiplier = "rademacher",
		seed = seed
	)$crit
	crit_coh_v3 <- .make_boot_crit_ref(
		F_hd_c,
		F_hd,
		F_pi = F_mu_coh,
		alpha = alpha,
		B = B,
		multiplier = "rademacher",
		seed = seed
	)$crit

	expect_equal(sc_cohort$critical_value, crit_coh_v2, tolerance = 1e-10)
	expect_gt(abs(sc_cohort$critical_value - crit_coh_v0), 1e-4)
	expect_gt(abs(sc_cohort$critical_value - crit_coh_v3), 1e-4)

	se_band_coh <- (sc_cohort$ci$simultaneous_ci_high -
		sc_cohort$ci$estimate) /
		sc_cohort$critical_value
	se_ref_coh <- sqrt(
		((N / (N - 1)) * colSums(F_hd^2) + colSums(F_mu_coh^2)) / n^2
	)
	expect_equal(se_band_coh, se_ref_coh, tolerance = 1e-10)

	# --- Event-study family ---
	sc_es <- simultaneousCIs(
		fit_hd,
		family = "event_study",
		method = "bootstrap",
		B = B,
		seed = seed
	)
	psi_es <- fetwfe:::.build_psi_tes_for_family(
		family = "event_study",
		contrasts = NULL,
		G = G,
		T = T_,
		num_treats = nt,
		cohort_offsets_int = offs$cohort_offsets_int,
		first_inds = offs$first_inds,
		cohort_probs_overall = fit_hd$cohort_probs_overall
	)
	K_es <- nrow(psi_es)
	a_beta_es <- matrix(0, p, K_es)
	a_beta_es[ti, ] <- t(psi_es)
	targets_es <- crossprod(A, a_beta_es)
	F_es <- fetwfe:::.build_regression_if_highdim(
		X,
		resid_q1,
		N,
		T_,
		targets_es,
		Sig = Sig_hd
	)
	E_cells <- matrix(0, p, nt)
	E_cells[cbind(ti, seq_len(nt))] <- 1
	cell_targets <- crossprod(A, E_cells)
	cells <- fetwfe:::.build_debiased_treat_cells_highdim(
		X,
		resid_q1,
		N,
		T_,
		theta_q1_slopes = theta_q1[-1],
		cell_targets = cell_targets,
		Sig = Sig_hd
	)
	j_cells <- fetwfe:::.build_j_list_for_family(
		family = "event_study",
		K = K_es,
		G = G,
		T = T_,
		cohort_offsets_int = offs$cohort_offsets_int,
		first_inds = offs$first_inds,
		cohort_probs_overall = fit_hd$cohort_probs_overall,
		d_inv_treat_sel = diag(nt)
	)
	A_db <- matrix(
		vapply(
			seq_len(K_es),
			function(k) as.numeric(j_cells[[k]] %*% cells$tau_db),
			numeric(G)
		),
		nrow = G,
		ncol = K_es
	)
	F_pi_es <- fetwfe:::.build_propensity_if(
		cohort_probs_overall = fit_hd$cohort_probs_overall,
		G = G,
		N = N,
		T = T_,
		A = A_db
	)
	expect_gt(max(abs(colMeans(F_es))), 1e-2)
	expect_lt(max(abs(colMeans(F_pi_es))), 1e-12)
	F_pi_es <- rbind(F_pi_es, mean_rows(psi_es))

	F_es_c <- F_es - rep(colMeans(F_es), each = N)
	crit_es_v2 <- .make_boot_crit_ref(
		F_es_c,
		F_es_c,
		F_pi = F_pi_es,
		alpha = alpha,
		B = B,
		multiplier = "rademacher",
		seed = seed
	)$crit
	crit_es_v0 <- .make_boot_crit_ref(
		F_es,
		F_es,
		F_pi = F_pi_es,
		alpha = alpha,
		B = B,
		multiplier = "rademacher",
		seed = seed
	)$crit
	crit_es_v3 <- .make_boot_crit_ref(
		F_es_c,
		F_es,
		F_pi = F_pi_es,
		alpha = alpha,
		B = B,
		multiplier = "rademacher",
		seed = seed
	)$crit

	expect_equal(sc_es$critical_value, crit_es_v2, tolerance = 1e-10)
	expect_gt(abs(sc_es$critical_value - crit_es_v0), 1e-4)
	expect_gt(abs(sc_es$critical_value - crit_es_v3), 1e-4)

	se_band_es <- (sc_es$ci$simultaneous_ci_high - sc_es$ci$estimate) /
		sc_es$critical_value
	se_ref_es <- sqrt(
		((N / (N - 1)) * colSums(F_es^2) + colSums(F_pi_es^2)) / n^2
	)
	expect_equal(se_band_es, se_ref_es, tolerance = 1e-10)

	expect_identical(sc_es$regime, "high-dimensional")
	expect_true(all(is.finite(sc_es$ci$simultaneous_ci_low)))
	expect_true(all(is.finite(sc_es$ci$simultaneous_ci_high)))
	expect_gte(sc_es$critical_value, sc_es$pointwise_critical_value)
	expect_false(is.null(sc_es$adjusted_p_values))
	expect_length(sc_es$adjusted_p_values, nrow(sc_es$ci))
	expect_true(all(
		sc_es$adjusted_p_values >= 0 & sc_es$adjusted_p_values <= 1
	))
})
