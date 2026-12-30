# BETWFE partial-selection SE fix: getPsiGUnfused() normalizes by full cohort
# block size k_full (not k_sel), plus a Monte Carlo SE/SD ratio check.

test_that("getPsiGUnfused invariant: t(psi_g) %*% theta_sel == cohort_tes[g]", {
	# Cohort 1 is indices 1..4 (k_full = 4); positions 1-2 selected (3-4 zeroed).
	psi_g <- fetwfe:::getPsiGUnfused(
		first_ind_g = 1,
		last_ind_g = 4,
		sel_treat_inds_shifted = c(1L, 2L, 5L)
	)
	expect_equal(psi_g, c(0.25, 0.25, 0))

	theta_sel <- c(1.0, 2.0, 3.0) # the bridge-selected coefficient values
	cohort_te_expected <- (1.0 + 2.0 + 0 + 0) / 4
	expect_equal(as.numeric(psi_g %*% theta_sel), cohort_te_expected)
})

test_that("getPsiGUnfused is bit-identical to pre-fix on full-selection (ETWFE/twfeCovs path)", {
	num_treats <- 7L
	psi_g <- fetwfe:::getPsiGUnfused(
		first_ind_g = 1,
		last_ind_g = 4,
		sel_treat_inds_shifted = seq_len(num_treats)
	)
	expect_equal(psi_g, c(0.25, 0.25, 0.25, 0.25, 0, 0, 0))
})

test_that("BETWFE SE/SD ratio is ~1 under partial selection (MC)", {
	skip_on_cran()

	coefs_template <- genCoefs(
		G = 2,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 4,
		seed = 42
	)

	n_reps <- 30
	catt_hat_1 <- numeric(n_reps)
	catt_se_1 <- numeric(n_reps)
	att_hat <- numeric(n_reps)
	att_se <- numeric(n_reps)

	for (i in seq_len(n_reps)) {
		sim <- simulateData(
			coefs_template,
			N = 300,
			sig_eps_sq = 1,
			sig_eps_c_sq = 1,
			seed = 8000L + i
		)
		# Muffle only the automatic-grid boundary warning when an occasional
		# Monte Carlo draw selects the smallest grid penalty across BLAS backends.
		res <- withCallingHandlers(
			betwfeWithSimulatedData(sim),
			warning = function(w) {
				if (
					grepl(
						"Selected lambda_star equals the smallest penalty on the grid",
						conditionMessage(w),
						fixed = TRUE
					)
				) {
					invokeRestart("muffleWarning")
				}
			}
		)
		catt_hat_1[i] <- res$catt_df[["estimate"]][1]
		catt_se_1[i] <- res$catt_df$se[1]
		att_hat[i] <- res$att_hat
		att_se[i] <- res$att_se
	}

	# Generous MC bounds.
	cohort1_ratio <- mean(catt_se_1, na.rm = TRUE) / sd(catt_hat_1)
	expect_gt(cohort1_ratio, 0.7)
	expect_lt(cohort1_ratio, 1.5)

	att_ratio <- mean(att_se, na.rm = TRUE) / sd(att_hat)
	expect_gt(att_ratio, 0.5)
	expect_lt(att_ratio, 3.0)
})
