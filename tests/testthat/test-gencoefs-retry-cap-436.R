# Retry cap (10,000 attempts) for genCoefsCore()'s density rejection loop.
# Match "in 10000 attempts" literally (fixed = TRUE) so larger caps or early
# validator rejections do not pass; guard every call with setTimeLimit().

test_that("a degenerate density errors instead of hanging (#436)", {
	setTimeLimit(elapsed = 60, transient = TRUE)
	on.exit(setTimeLimit(), add = TRUE)

	expect_error(
		genCoefsCore(G = 3, T = 5, d = 2, density = 1e-300, eff_size = 1),
		"in 10000 attempts",
		fixed = TRUE
	)
})

test_that("the retry-cap error is identical from both doors and sets no call (#436)", {
	# Re-arm setTimeLimit() per call: an elapsed limit disarms once it fires.
	on.exit(setTimeLimit(), add = TRUE)

	setTimeLimit(elapsed = 60, transient = TRUE)
	e_core <- tryCatch(
		genCoefsCore(G = 3, T = 5, d = 2, density = 1e-300, eff_size = 1),
		error = function(e) e
	)
	setTimeLimit(elapsed = 60, transient = TRUE)
	e_gc <- tryCatch(
		genCoefs(G = 3, T = 5, d = 2, density = 1e-300, eff_size = 1),
		error = function(e) e
	)

	expect_true(grepl("in 10000 attempts", msg_of(e_core), fixed = TRUE))

	# Both entry points emit identical text (no function name prefix).
	expect_identical(msg_of(e_gc), msg_of(e_core))

	expect_null(call_of(e_core))
	expect_null(call_of(e_gc))
})

test_that("the capped loop makes exactly 10,000 draws, no more and no fewer (#436)", {
	setTimeLimit(elapsed = 60, transient = TRUE)
	on.exit(setTimeLimit(), add = TRUE)

	# p = 50 here; compare .Random.seed to pin exactly 10,000 rbinom() draws.
	seed_now <- function() get(".Random.seed", envir = globalenv())

	set.seed(1)
	invisible(tryCatch(
		genCoefsCore(G = 3, T = 5, d = 2, density = 1e-300, eff_size = 1),
		error = function(e) NULL
	))
	after <- seed_now()

	set.seed(1)
	for (i in seq_len(10000L)) {
		invisible(rbinom(n = 50, size = 1, prob = 1e-300))
	}
	expect_identical(after, seed_now())
})

test_that("a workable density still returns with the cap in place (#436)", {
	# Positive control: workable density succeeds well within the 10,000-attempt cap.
	setTimeLimit(elapsed = 60, transient = TRUE)
	on.exit(setTimeLimit(), add = TRUE)

	res <- genCoefsCore(
		G = 3,
		T = 5,
		d = 2,
		density = 0.01,
		eff_size = 1,
		seed = 1
	)

	expect_identical(names(res), c("beta", "theta"))
	expect_true(sum(res$theta != 0) > 0)
})
