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

	# The response counts as another column.
	pd$f_B <- pd$y
	expect_error(
		fetwfe(pd, "time", "unit", "treatment", "f_B", covs = "f"),
		"factor covariate 'f' are not unique: f_B"
	)
})

test_that("a dummy may have the name of another factor covariate (#599)", {
	# `region_south` is replaced by its own dummy, so the name is free.
	df <- data.frame(
		region = factor(c("north", "south", "south", "north")),
		region_south = factor(c("no", "no", "yes", "yes"))
	)
	for (covs in list(names(df), rev(names(df)))) {
		res <- processFactors(df, covs)
		expect_setequal(res$covs, c("region_south", "region_south_yes"))
		expect_setequal(colnames(res$pdata), res$covs)
		expect_equal(res$pdata$region_south, c(0, 1, 1, 0))
		expect_equal(res$pdata$region_south_yes, c(0, 0, 1, 1))
	}
})
