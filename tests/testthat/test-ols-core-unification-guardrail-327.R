# Golden numeric fingerprints for etwfe() and twfeCovs() across a fixture
# matrix (wsum catches element reorderings that plain sums miss).

.fp_327 <- function(fit) {
	v <- c(
		fit$att_hat,
		fit$att_se,
		fit$att_p_value,
		as.numeric(fit$catt_hats),
		as.numeric(fit$catt_ses),
		as.numeric(unlist(
			fit$catt_df[c("estimate", "se", "ci_low", "ci_high", "p_value")]
		)),
		as.numeric(fit$beta_hat)
	)
	v <- v[is.finite(v)]
	c(
		n = length(v),
		sum = sum(v),
		sumsq = sum(v^2),
		sumabs = sum(abs(v)),
		wsum = sum(v * seq_along(v)),
		mx = max(v),
		mn = min(v)
	)
}

.mk_327 <- function(
	estimator,
	G,
	T,
	d,
	se_type = "default",
	add_ridge = FALSE,
	reml = FALSE,
	indep = FALSE,
	seed = 1
) {
	co <- genCoefs(
		G = G,
		T = T,
		d = d,
		density = 0.5,
		eff_size = 2,
		seed = seed
	)
	dat <- simulateData(
		co,
		N = 80,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
	args <- list(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		se_type = se_type,
		add_ridge = add_ridge,
		verbose = FALSE
	)
	if (!reml) {
		args$sig_eps_sq <- 1
		args$sig_eps_c_sq <- 0.5
	}
	if (indep) {
		args$indep_counts <- dat$indep_counts
	}
	do.call(estimator, args)
}

.CONFIGS_327 <- list(
	c1_base = list(G = 3, T = 5, d = 2),
	c2_cluster = list(G = 3, T = 5, d = 2, se_type = "cluster"),
	c3_ridge = list(G = 3, T = 5, d = 2, add_ridge = TRUE),
	c4_d0 = list(G = 3, T = 5, d = 0),
	c5_bigGT = list(G = 4, T = 6, d = 3),
	c6_reml = list(G = 3, T = 5, d = 2, reml = TRUE),
	# Exercises the two-sample indep_counts branch of getTeResultsOLS().
	c7_indep = list(G = 3, T = 5, d = 2, indep = TRUE)
)

.GOLDEN_327 <- list(
	etwfe_c1_base = c(
		n = 74,
		sum = 64.7664401792,
		sumsq = 317.9425830540,
		sumabs = 115.0059878655,
		wsum = 2281.6960680679,
		mx = 6.1470871639,
		mn = -4.3501244277
	),
	etwfe_c2_cluster = c(
		n = 74,
		sum = 64.5699921010,
		sumsq = 316.8345664415,
		sumabs = 114.5011085983,
		wsum = 2279.1318402377,
		mx = 6.1470871639,
		mn = -4.3501244277
	),
	etwfe_c3_ridge = c(
		n = 74,
		sum = 64.7664429655,
		sumsq = 317.9425749316,
		sumabs = 115.0059870683,
		wsum = 2281.6961809725,
		mx = 6.1470871425,
		mn = -4.3501243957
	),
	etwfe_c4_d0 = c(
		n = 40,
		sum = -38.7019462851,
		sumsq = 113.2459751558,
		sumabs = 47.2981796761,
		wsum = -917.5866981880,
		mx = 0.8375383371,
		mn = -4.3645520168
	),
	etwfe_c5_bigGT = c(
		n = 126,
		sum = 102.7612422597,
		sumsq = 509.3993156056,
		sumabs = 189.8735434657,
		wsum = 6918.3608773815,
		mx = 5.0557565710,
		mn = -6.0813684237
	),
	etwfe_c6_reml = c(
		n = 74,
		sum = 64.8277128755,
		sumsq = 318.3197704012,
		sumabs = 115.1722179837,
		wsum = 2282.5379850833,
		mx = 6.1470871639,
		mn = -4.3501244277
	),
	etwfe_c7_indep = c(
		n = 74,
		sum = 64.7617318225,
		sumsq = 317.8853374339,
		sumabs = 115.0012795088,
		wsum = 2281.4846913677,
		mx = 6.1470871639,
		mn = -4.3501244277
	),
	twfeCovs_c1_base = c(
		n = 36,
		sum = 29.1971312905,
		sumsq = 168.3314951753,
		sumabs = 45.9905287490,
		wsum = 909.7626762224,
		mx = 8.5910974771,
		mn = -1.6438739355
	),
	twfeCovs_c2_cluster = c(
		n = 36,
		sum = 35.4856353746,
		sumsq = 214.9991399560,
		sumabs = 62.6399867145,
		wsum = 998.2267140356,
		mx = 8.5910974771,
		mn = -3.4036844635
	),
	twfeCovs_c3_ridge = c(
		n = 36,
		sum = 29.1971325105,
		sumsq = 168.3314886536,
		sumabs = 45.9905276529,
		wsum = 909.7626881488,
		mx = 8.5910974716,
		mn = -1.6438738578
	),
	twfeCovs_c4_d0 = c(
		n = 34,
		sum = -29.9225141363,
		sumsq = 96.4450429523,
		sumabs = 39.8082467632,
		wsum = -562.3340014481,
		mx = 1.0096134340,
		mn = -4.2026152336
	),
	twfeCovs_c5_bigGT = c(
		n = 47,
		sum = 18.7333293866,
		sumsq = 149.1006495149,
		sumabs = 57.7232628291,
		wsum = 433.7643383748,
		mx = 4.8234909382,
		mn = -5.3456430169
	),
	twfeCovs_c6_reml = c(
		n = 36,
		sum = 29.3188676174,
		sumsq = 168.6433121169,
		sumabs = 46.2322216494,
		wsum = 911.6220680374,
		mx = 8.5910974771,
		mn = -1.6704779111
	),
	twfeCovs_c7_indep = c(
		n = 36,
		sum = 29.3927640787,
		sumsq = 168.2582320393,
		sumabs = 45.9664745630,
		wsum = 910.1206999404,
		mx = 8.5910974771,
		mn = -1.6438739355
	)
)

test_that("etwfe() / twfeCovs() numeric output matches its golden fingerprint to numeric tolerance (#327)", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	for (est in c("etwfe", "twfeCovs")) {
		for (nm in names(.CONFIGS_327)) {
			cfg <- .CONFIGS_327[[nm]]
			fit <- do.call(
				.mk_327,
				c(list(estimator = get(est)), cfg)
			)
			key <- paste0(est, "_", nm)
			# Confirm indep_counts was used rather than falling back to in-sample.
			if (isTRUE(cfg$indep)) {
				expect_true(isTRUE(fit$indep_counts_used), info = key)
			}
			expect_equal(.fp_327(fit), .GOLDEN_327[[key]], info = key)
		}
	}
})
