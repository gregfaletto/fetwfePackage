# Targeted-sparsity mode for `genCoefs()` / `genCoefsCore()`
# (`n_signal_cohorts` and `treat_base_levels`). `v2_truth()` proxies cohort-
# weight variance V2 (positive iff per-cohort effects are heterogeneous).

# Golden vectors pinning the default uniform-density path against drift.
GOLD0_BETA <- c(0, 0, 0, 2, 2, 2, 0, 0, 2, 2, 2, 0, 2, 4, 2, 2)
GOLD0_THETA <- c(0, 0, 0, 0, 0, 2, 0, 0, 2, 0, 0, 0, 2, 2, 2, 0)
GOLD2_BETA <- c(
	0,
	0,
	0,
	-2,
	-2,
	-2,
	0,
	0,
	2,
	0,
	0,
	0,
	2,
	-2,
	-2,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	2,
	0,
	0,
	0,
	2,
	0,
	0,
	0,
	2,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	2,
	0,
	0,
	0,
	-2,
	0,
	0,
	0,
	-2,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	2,
	0,
	0,
	-2,
	-2,
	0,
	0,
	-2,
	-2,
	0,
	0,
	-2,
	-2,
	2,
	0,
	-2,
	-2,
	0,
	0,
	-2,
	-2,
	0,
	0
)
GOLD2_THETA <- c(
	0,
	0,
	0,
	0,
	0,
	-2,
	0,
	0,
	2,
	0,
	0,
	0,
	2,
	-2,
	-2,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	2,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	2,
	0,
	0,
	0,
	-2,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	2,
	0,
	0,
	0,
	2,
	0,
	0,
	-2,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	2,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	0
)

v2_truth <- function(te) {
	sum(te$cohort_weights * (te$actual_cohort_tes - te$att_true)^2)
}

test_that("default (both new args NULL) is byte-identical to the uniform path (#332)", {
	set.seed(7)
	g0 <- genCoefs(G = 3, T = 5, d = 0, density = 0.3, eff_size = 2, seed = 11L)
	expect_identical(g0$beta, GOLD0_BETA)
	expect_identical(g0$theta, GOLD0_THETA)

	set.seed(7)
	g2 <- genCoefs(G = 3, T = 5, d = 4, density = 0.3, eff_size = 2, seed = 11L)
	expect_identical(g2$beta, GOLD2_BETA)
	expect_identical(g2$theta, GOLD2_THETA)

	# Re-seed before each compared call since genCoefs() advances the RNG stream.
	set.seed(7)
	a <- genCoefs(G = 3, T = 5, d = 4, density = 0.3, eff_size = 2, seed = 11L)
	set.seed(7)
	b <- genCoefs(
		G = 3,
		T = 5,
		d = 4,
		density = 0.3,
		eff_size = 2,
		n_signal_cohorts = NULL,
		treat_base_levels = NULL,
		seed = 11L
	)
	expect_identical(a$beta, b$beta)
	expect_identical(a$theta, b$theta)
})

test_that("count mode yields exact sparsity + att != 0 + V2 > 0 at p >> num_treats (#332)", {
	num_treats <- getNumTreats(G = 3, T = 5)
	p <- getP(G = 3, T = 5, d = 40, num_treats = num_treats)
	expect_gt(p, 3 * 5 * 40 / 3)
	expect_gt(p, 40 * 5)

	for (fs in c("cohort", "event_study")) {
		for (k in 1:2) {
			coefs <- genCoefs(
				G = 3,
				T = 5,
				d = 40,
				density = 0.2,
				eff_size = 2,
				fusion_structure = fs,
				n_signal_cohorts = k,
				seed = 1L
			)
			info <- paste0(fs, " k=", k)
			expect_identical(sum(coefs$theta != 0), k, info = info)
			te <- getTes(coefs)
			expect_true(te$att_true != 0, info = info)
			expect_gt(v2_truth(te), 0)
			expect_gt(length(unique(round(te$actual_cohort_tes, 8))), 1L)
			# Count mode skips first_inds[1], leaving cohort 1 at baseline 0.
			expect_equal(te$actual_cohort_tes[1], 0, info = info)
		}
	}
})

test_that("explicit treat_base_levels places exact bases and stays heterogeneous (#332)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 40,
		density = 0.2,
		eff_size = 2,
		treat_base_levels = c(0, 1.5, 0),
		seed = 1L
	)
	expect_identical(sum(coefs$theta != 0), 1L)
	te <- getTes(coefs)
	expect_true(te$att_true != 0)
	expect_gt(v2_truth(te), 0)
	# Cohort fusion accumulates bases: (0, 1.5, 0) -> (0, 1.5, 1.5).
	expect_equal(te$actual_cohort_tes, c(0, 1.5, 1.5))
})

test_that("explicit treat_base_levels under event_study fusion is non-degenerate (#343)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 40,
		density = 0.2,
		eff_size = 2,
		treat_base_levels = c(0, 1.5, 0),
		fusion_structure = "event_study",
		seed = 1L
	)
	expect_identical(sum(coefs$theta != 0), 1L)
	te <- getTes(coefs)
	expect_true(te$att_true != 0)
	expect_gt(v2_truth(te), 0)
	expect_equal(te$actual_cohort_tes, c(0, 0.5, 0.75))
})

test_that("simulateData() / getTes() consume a targeted coefs object unchanged (#332)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 40,
		density = 0.2,
		eff_size = 2,
		n_signal_cohorts = 2,
		seed = 1L
	)
	sim <- simulateData(
		coefs,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 7L
	)
	expect_identical(sim$coefs, coefs$beta)
})

test_that("targeted-sparsity validation + non-degeneracy guards fire (#332)", {
	mk <- function(...) {
		genCoefs(
			G = 3,
			T = 5,
			d = 40,
			density = 0.2,
			eff_size = 2,
			seed = 1L,
			...
		)
	}
	expect_error(
		mk(n_signal_cohorts = 1, treat_base_levels = c(0, 1, 0)),
		"at most one of"
	)
	expect_error(mk(n_signal_cohorts = 3), "<= G - 1")
	expect_error(mk(n_signal_cohorts = 1.5), "positive ")
	expect_error(mk(treat_base_levels = c(1, 2)), "length G")
	expect_error(
		genCoefs(
			G = 1,
			T = 5,
			d = 40,
			density = 0.2,
			eff_size = 2,
			n_signal_cohorts = 1,
			seed = 1L
		),
		"requires G >= 2"
	)
	expect_error(
		genCoefs(
			G = 3,
			T = 5,
			d = 40,
			density = 0.2,
			eff_size = 0,
			n_signal_cohorts = 2,
			seed = 1L
		),
		"all-zero cohort effects"
	)
	# c(m, 0, 0) maps to homogeneous (m, m, m), so V2 == 0.
	expect_error(
		mk(treat_base_levels = c(2, 0, 0)),
		"homogeneous cohort effects"
	)
})
