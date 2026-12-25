# #599: a generated factor dummy must not share its name with another column.

test_that("a colliding factor dummy name is rejected (#599)", {
	pd <- simulateData(
		genCoefs(G = 2, T = 4, d = 1, density = 0.5, eff_size = 1, seed = 599),
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		seed = 599
	)$pdata
	i <- match(pd$unit, unique(pd$unit))
	pd$f <- factor(rep_len(c("A", "B"), 60)[i])
	pd$f_B <- pd$cov1

	for (fn in list(fetwfe, etwfe, betwfe, twfeCovs)) {
		expect_error(
			fn(
				pdata = pd,
				time_var = "time",
				unit_var = "unit",
				treatment = "treatment",
				response = "y",
				covs = c("f", "f_B"),
				sig_eps_sq = 1,
				sig_eps_c_sq = 1
			),
			"factor covariate 'f' are not unique: f_B"
		)
	}

	# Two factors can also generate the same name.
	df <- data.frame(
		a = factor(c("x", "b_c"), levels = c("x", "b_c")),
		a_b = factor(c("a", "c"))
	)
	expect_error(
		processFactors(df, c("a", "a_b")),
		"factor covariate 'a_b' are not unique: a_b_c"
	)

	# So can two levels of one factor: an explicit NA level and a level "NA".
	df <- data.frame(
		f = factor(c("A", NA, "NA"), levels = c("A", NA, "NA"), exclude = NULL)
	)
	expect_error(
		processFactors(df, "f"),
		"factor covariate 'f' are not unique: f_NA"
	)
})
