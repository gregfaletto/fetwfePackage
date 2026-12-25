# #611: beta has the full-interaction length for either value of gen_ints,
# which changes only the returned X and p.

test_that("gen_ints changes only the returned X and p (#611)", {
	sim <- function(beta, gen_ints) {
		simulateDataCore(
			N = 40,
			T = 4,
			G = 2,
			d = 2,
			sig_eps_sq = 1,
			sig_eps_c_sq = 1,
			beta = beta,
			seed = 611,
			gen_ints = gen_ints
		)
	}
	p_full <- getP(G = 2, T = 4, d = 2, num_treats = 5)
	beta <- seq_len(p_full) / p_full
	with_ints <- sim(beta, TRUE)
	without_ints <- sim(beta, FALSE)

	expect_equal(without_ints$y, with_ints$y)
	expect_equal(without_ints$pdata, with_ints$pdata)
	expect_identical(ncol(with_ints$X), as.integer(p_full))
	# G + (T - 1) + d + num_treats columns, with no interactions.
	expect_identical(ncol(without_ints$X), 12L)
	expect_equal(c(with_ints$p, without_ints$p), c(p_full, 12))

	# That shorter length is not accepted for beta, and the message does not
	# name a gen_ints value the caller did not pass.
	for (gen_ints in c(TRUE, FALSE)) {
		err <- expect_error(
			sim(rnorm(12), gen_ints),
			"length\\(beta\\) must be"
		)
		expect_false(grepl("gen_ints", conditionMessage(err)))
	}
})
