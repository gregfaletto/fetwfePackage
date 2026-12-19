# Review sweep regressions: processFactors() dummy naming, ambient RNG
# preservation on invalid-arg errors, and scale-relative degeneracy guards.

test_that("processFactors() names factor dummies as factorVar_levelName (#399)", {
	df <- data.frame(
		y = 1:6,
		group = factor(c("A", "B", "A", "C", "B", "C")),
		x1 = 11:16
	)
	res <- processFactors(df, c("group", "x1"))

	dummy_covs <- setdiff(res$covs, "x1")
	expect_identical(sort(dummy_covs), c("group_B", "group_C"))
	expect_true("x1" %in% res$covs)
	expect_false("group" %in% res$covs)

	expect_false(any(grepl("pdata", res$covs, fixed = TRUE)))
	expect_false(any(grepl("[[", res$covs, fixed = TRUE)))

	expect_true(all(c("group_B", "group_C") %in% colnames(res$pdata)))
	expect_false("group" %in% colnames(res$pdata))
})

test_that("genCoefs() invalid-arg error leaves the ambient RNG untouched (#399)", {
	# Non-NULL seed exposes pre-validation reseeding on the error path.
	set.seed(1)
	before <- .Random.seed
	expect_error(
		genCoefs(G = 3, T = -1, d = 2, density = 0.5, eff_size = 1, seed = 123)
	)
	expect_identical(.Random.seed, before)

	set.seed(1)
	expect_error(
		genCoefs(G = 3, T = -1, d = 2, density = 0.5, eff_size = 1, seed = 123)
	)
	got <- runif(1)
	set.seed(1)
	expect_identical(got, runif(1))
})

test_that("simulateDataCore() invalid-arg error leaves the ambient RNG untouched (#399)", {
	num_treats <- getNumTreats(G = 3, T = 4)
	beta_ok <- rep(0.1, getP(G = 3, T = 4, d = 1, num_treats = num_treats))

	set.seed(2)
	before <- .Random.seed
	expect_error(
		simulateDataCore(
			N = -5,
			T = 4,
			d = 1,
			G = 3,
			sig_eps_sq = 1,
			sig_eps_c_sq = 1,
			beta = beta_ok,
			seed = 123,
			distribution = "gaussian"
		)
	)
	expect_identical(.Random.seed, before)
})

test_that("genCoefs() targeted degeneracy guards use a scale-relative tolerance (#399)", {
	G <- 3
	T <- 5
	d <- 0
	mk <- function(tbl) {
		genCoefs(
			G = G,
			T = T,
			d = d,
			density = 0.5,
			eff_size = 1,
			treat_base_levels = tbl,
			seed = 1
		)
	}

	expect_error(mk(rep(0, G)), "all-zero cohort effects") # att == 0 (guard 1)
	expect_error(mk(c(1, 0, 0)), "homogeneous cohort effects") # V2 == 0 (guard 2)

	# Below the scale-relative homogeneity tolerance (distinct doubles still error).
	expect_error(mk(c(1, 1e-9, 0)))

	expect_s3_class(mk(c(0, 0.01, 0.02)), "FETWFE_coefs")
	expect_s3_class(mk(c(1, 1e-7, 0)), "FETWFE_coefs")
})
