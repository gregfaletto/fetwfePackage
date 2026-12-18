library(testthat)
library(fetwfe)

# Tests `getSecondVarTermDataApp()` (R/variance_machinery.R) for the
# column-index off-diagonal Jacobian term in FETWFE's `att_var_2`.

# Regime chosen for a large buggy-vs-fixed gap in att_var_2.
.make_var2_fit <- function() {
	set.seed(31)
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 0,
		density = 0.5,
		eff_size = 2,
		seed = 31
	)
	sim <- simulateData(
		coefs,
		N = 300,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 31
	)
	res <- fetwfeWithSimulatedData(sim, q = 0.5)

	R_val <- res$G
	T_val <- res$T
	N_val <- res$N
	num_treats <- length(res$treat_inds)
	first_inds <- fetwfe:::getFirstInds(R_val, T_val)
	cohort_probs_overall <- unname(res$cohort_probs_overall)

	theta_hat_slopes <- res$internal$theta_hat[2:(res$p + 1)]
	sel_treat_inds_shifted <- which(theta_hat_slopes[res$treat_inds] != 0)
	theta_hat_treat_sel <- theta_hat_slopes[res$treat_inds][
		sel_treat_inds_shifted
	]
	d_inv_full <- fetwfe:::genInvTwoWayFusionTransformMat(
		num_treats,
		first_inds,
		R_val
	)
	d_inv_treat_sel <- d_inv_full[, sel_treat_inds_shifted, drop = FALSE]

	# Full cohort-g block in 1:num_treats indexing (rows of d_inv_treat_sel),
	# not restricted to selected theta support.
	sel_inds <- list()
	for (g in 1:R_val) {
		first_ind_g <- first_inds[g]
		last_ind_g <- if (g < R_val) first_inds[g + 1] - 1 else num_treats
		sel_inds[[g]] <- first_ind_g:last_ind_g
	}

	list(
		res = res,
		G = R_val,
		T = T_val,
		N = N_val,
		num_treats = num_treats,
		first_inds = first_inds,
		cohort_probs_overall = cohort_probs_overall,
		theta_hat_treat_sel = theta_hat_treat_sel,
		d_inv_treat_sel = d_inv_treat_sel,
		sel_inds = sel_inds,
		sel_treat_inds_shifted = sel_treat_inds_shifted
	)
}

# `off_use_outer` selects the wrong (outer-loop) vs right (column-index)
# off-diagonal Jacobian index.
.overall_var_2 <- function(fit, off_use_outer) {
	R_val <- fit$G
	T_val <- fit$T
	N_val <- fit$N
	cp <- fit$cohort_probs_overall
	S <- sum(cp)
	sel_inds <- fit$sel_inds
	d_inv <- fit$d_inv_treat_sel

	Sigma_pi_hat <- -outer(cp, cp)
	diag(Sigma_pi_hat) <- cp * (1 - cp)

	J <- matrix(0, nrow = R_val, ncol = ncol(d_inv))
	for (g in 1:R_val) {
		cons_g <- (S - cp[g]) / S^2
		J[g, ] <- cons_g * colMeans(d_inv[sel_inds[[g]], , drop = FALSE])
		for (g2 in setdiff(1:R_val, g)) {
			idx_pi <- if (off_use_outer) g else g2
			cons_off <- cp[idx_pi] / S^2
			J[g, ] <- J[g, ] -
				cons_off * colMeans(d_inv[sel_inds[[g2]], , drop = FALSE])
		}
	}

	T_val *
		as.numeric(
			t(fit$theta_hat_treat_sel) %*%
				t(J) %*%
				Sigma_pi_hat %*%
				J %*%
				fit$theta_hat_treat_sel
		) /
		(N_val * T_val)
}

test_that("FETWFE att_var_2 helper matches the Jacobian by hand", {
	fit <- .make_var2_fit()
	var2_handcomputed <- .overall_var_2(fit, off_use_outer = FALSE)

	var2_helper <- fetwfe:::getSecondVarTermDataApp(
		sel_treat_inds_shifted = fit$sel_treat_inds_shifted,
		cohort_probs_overall = fit$cohort_probs_overall,
		first_inds = fit$first_inds,
		theta_hat_treat_sel = fit$theta_hat_treat_sel,
		num_treats = fit$num_treats,
		N = fit$N,
		T = fit$T,
		G = fit$G,
		d_inv_treat_sel = fit$d_inv_treat_sel
	)

	expect_equal(var2_helper, var2_handcomputed, tolerance = 1e-10)
})

# Isolates var_2 by holding beta_hat fixed and resampling pi_hat multinomially.
test_that("FETWFE corrected var_2 matches a multinomial-resampling MC", {
	skip_on_cran()
	fit <- .make_var2_fit()

	beta_treat_sel <- as.numeric(
		fit$d_inv_treat_sel %*% fit$theta_hat_treat_sel
	)
	block_means <- sapply(
		fit$sel_inds,
		function(idx) mean(beta_treat_sel[idx])
	)

	cp <- fit$cohort_probs_overall
	S <- sum(cp)
	p_full <- c(cp, 1 - S)

	g_fn <- function(pi_vec) {
		Sv <- sum(pi_vec)
		sum(pi_vec / Sv * block_means)
	}

	set.seed(42)
	n_mc <- 10000L
	g_draws <- numeric(n_mc)
	for (i in seq_len(n_mc)) {
		pi_hat_full <- rmultinom(1, fit$N, p_full)[, 1] / fit$N
		g_draws[i] <- g_fn(pi_hat_full[1:fit$G])
	}
	mc_var <- var(g_draws)

	var2_corrected <- fetwfe:::getSecondVarTermDataApp(
		sel_treat_inds_shifted = fit$sel_treat_inds_shifted,
		cohort_probs_overall = fit$cohort_probs_overall,
		first_inds = fit$first_inds,
		theta_hat_treat_sel = fit$theta_hat_treat_sel,
		num_treats = fit$num_treats,
		N = fit$N,
		T = fit$T,
		G = fit$G,
		d_inv_treat_sel = fit$d_inv_treat_sel
	)
	var2_buggy <- .overall_var_2(fit, off_use_outer = TRUE)

	expect_lt(abs(var2_corrected / mc_var - 1), 0.05)
	expect_gt(abs(var2_buggy / mc_var - 1), 0.15)
})

test_that("FETWFE att_var_2 helper differs from the buggy formula (anti-regression)", {
	fit <- .make_var2_fit()
	var2_corrected <- .overall_var_2(fit, off_use_outer = FALSE)
	var2_buggy <- .overall_var_2(fit, off_use_outer = TRUE)

	expect_gt(abs(var2_corrected / var2_buggy - 1), 0.10)
	expect_gt(var2_corrected, 0)
	expect_gt(var2_buggy, 0)
})
