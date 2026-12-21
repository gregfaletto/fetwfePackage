# High-dim (p >= NT) betwfe bootstrap band falls back to fixed-p, warns,
# and under-covers even on a sparse truth.

test_that("non-fetwfe (betwfe) high-dim bootstrap band under-covers + warns (#308)", {
	skip_on_cran()

	G <- 3L
	T_ <- 5L
	# Sparse truth (one non-zero cohort): favorable regime, yet still under-covers.
	coefs <- genCoefs(
		G = G,
		T = T_,
		d = 20,
		density = 0.08,
		eff_size = 6,
		seed = 11
	)
	truth <- getTes(coefs)$actual_cohort_tes # length-G cohort ATTs; ~ (4.5, 0, 0)

	fit_one <- function(rep_seed) {
		dat <- simulateData(
			coefs,
			N = 60,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = rep_seed
		)
		dat$indep_counts <- NA
		betwfe(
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

	bfit1 <- fit_one(1001L)
	expect_gte(ncol(bfit1$internal$X_final), nrow(bfit1$internal$X_final)) # p >= NT
	expect_true(any(bfit1$beta_hat[bfit1$treat_inds] != 0))
	expect_warning(
		bo1 <- simultaneousCIs(
			bfit1,
			family = "cohort",
			method = "bootstrap",
			B = 200,
			seed = 1L
		),
		"no desparsified band",
		fixed = TRUE
	)
	expect_identical(bo1$regime, "fixed-p") # NOT the fetwfe-only desparsified path
	expect_identical(nrow(bo1$ci), G) # G cohort rows, in cohort order

	# Restrict coverage to non-degenerate fixed-p fallback reps (excluding
	# all-zeroed bridge fits that take the degenerate early exit).
	nreps <- 40L
	covered <- logical(nreps)
	on_308_path <- logical(nreps)
	for (r in seq_len(nreps)) {
		bfit <- fit_one(1000L + r)
		bo <- suppressWarnings(simultaneousCIs(
			bfit,
			family = "cohort",
			method = "bootstrap",
			B = 200,
			seed = r
		))
		on_308_path[r] <- identical(bo$regime, "fixed-p") &&
			any(bfit$beta_hat[bfit$treat_inds] != 0)
		covered[r] <- all(
			truth >= bo$ci$simultaneous_ci_low &
				truth <= bo$ci$simultaneous_ci_high
		)
	}
	expect_gt(sum(on_308_path), 20L)
	coverage <- mean(covered[on_308_path]) # nominal 0.95; ~0.09 on the #308 path
	expect_lt(coverage, 0.6)
})
