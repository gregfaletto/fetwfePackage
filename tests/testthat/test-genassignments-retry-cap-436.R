# Retry cap (1,000,000 attempts) for genAssignments() cohort sampling.
# Pass seed = NA after set.seed() to stay reproducible without triggering the
# NULL-seed warning.

.gar436_coefs_plain <- genCoefs(
	G = 30,
	T = 31,
	d = 1,
	density = 0.2,
	eff_size = 1,
	seed = 1L
)

.gar436_coefs_grc <- genCoefs(
	G = 12,
	T = 13,
	d = 4,
	density = 0.2,
	eff_size = 1,
	seed = 2L
)

.gar436_coefs_boundary <- genCoefs(
	G = 10,
	T = 11,
	d = 1,
	density = 0.2,
	eff_size = 1,
	seed = 3L
)

test_that("an infeasible N = G + 1 panel errors instead of hanging (#436)", {
	skip_on_cran()
	setTimeLimit(elapsed = 60, transient = TRUE)
	on.exit(setTimeLimit(), add = TRUE)

	# N = G + 1 = 31 is at the floor where success probability is negligible.
	set.seed(1)
	expect_error(
		simulateData(
			.gar436_coefs_plain,
			N = 31,
			sig_eps_sq = 0.5,
			sig_eps_c_sq = 0.5,
			seed = NA
		),
		"in 1000000 attempts",
		fixed = TRUE
	)
})

test_that("an infeasible guarantee_rank_condition panel errors instead of hanging (#436)", {
	skip_on_cran()
	setTimeLimit(elapsed = 60, transient = TRUE)
	on.exit(setTimeLimit(), add = TRUE)

	# N = (G + 1) * (d + 1) = 65 is at the guarantee_rank_condition floor.
	set.seed(2)
	e <- tryCatch(
		simulateData(
			.gar436_coefs_grc,
			N = 65,
			sig_eps_sq = 0.5,
			sig_eps_c_sq = 0.5,
			guarantee_rank_condition = TRUE,
			seed = NA
		),
		error = function(e) e
	)

	expect_true(grepl("in 1000000 attempts", msg_of(e), fixed = TRUE))

	# Match concrete message substrings rather than "d + 1" or bare "25%".
	expect_true(grepl("at least 5 units", msg_of(e), fixed = TRUE))
	expect_true(grepl("25% more is usually enough", msg_of(e), fixed = TRUE))

	# Pin N and G ordering in the message.
	expect_true(grepl("at N = 65 and G = 12", msg_of(e), fixed = TRUE))

	expect_null(call_of(e))
})

test_that("a feasible boundary panel still succeeds with the cap in place (#436)", {
	setTimeLimit(elapsed = 60, transient = TRUE)
	on.exit(setTimeLimit(), add = TRUE)

	# G = 10, N = 11 is feasible near the boundary (expected ~7,148 draws).
	set.seed(3)
	sim <- simulateData(
		.gar436_coefs_boundary,
		N = 11,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = NA
	)

	expect_s3_class(sim, "FETWFE_simulated")
	expect_equal(nrow(sim$pdata), 11 * 11)
})

test_that("a comfortable panel returns promptly in both bar modes (#436)", {
	setTimeLimit(elapsed = 60, transient = TRUE)
	on.exit(setTimeLimit(), add = TRUE)

	set.seed(4)
	sim_plain <- simulateData(
		.gar436_coefs_plain,
		N = 200,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	expect_s3_class(sim_plain, "FETWFE_simulated")
	expect_equal(nrow(sim_plain$pdata), 200 * 31)

	# Re-arm setTimeLimit() before the second call (elapsed limits disarm on fire).
	setTimeLimit(elapsed = 60, transient = TRUE)
	set.seed(5)
	sim_grc <- simulateData(
		.gar436_coefs_grc,
		N = 300,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = TRUE,
		seed = NA
	)
	expect_s3_class(sim_grc, "FETWFE_simulated")
	expect_equal(nrow(sim_grc$pdata), 300 * 13)
})
