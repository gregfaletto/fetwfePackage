# Tests for named `catt_hats` and default integer `rownames(catt_df)` across
# `calc_ses = FALSE` and `calc_ses = TRUE` fits (#571).

test_that("catt_hats is named and rownames(catt_df) are default integers under calc_ses = FALSE (#571)", {
	coefs <- genCoefs(
		G = 2,
		T = 4,
		d = 1,
		density = 0.8,
		eff_size = 2,
		seed = 42
	)
	sim <- simulateData(
		coefs,
		N = 24,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = TRUE,
		seed = 42
	)

	fit_fetwfe_q1 <- fetwfeWithSimulatedData(
		sim,
		q = 1,
		lambda_selection = "bic"
	)
	expect_false(fit_fetwfe_q1$calc_ses)
	expect_true(fit_fetwfe_q1$att_selected)
	expect_identical(names(fit_fetwfe_q1$catt_hats), c("2", "3"))
	expect_identical(
		names(fit_fetwfe_q1$catt_hats),
		as.character(fit_fetwfe_q1$catt_df$cohort)
	)
	expect_identical(
		rownames(fit_fetwfe_q1$catt_df),
		as.character(seq_len(nrow(fit_fetwfe_q1$catt_df)))
	)

	fit_betwfe_q1 <- betwfeWithSimulatedData(
		sim,
		q = 1,
		lambda_selection = "bic"
	)
	expect_false(fit_betwfe_q1$calc_ses)
	expect_true(fit_betwfe_q1$att_selected)
	expect_identical(
		names(fit_betwfe_q1$catt_hats),
		as.character(fit_betwfe_q1$catt_df$cohort)
	)
	expect_identical(
		rownames(fit_betwfe_q1$catt_df),
		as.character(seq_len(nrow(fit_betwfe_q1$catt_df)))
	)

	fit_fetwfe_nogls <- suppressWarnings(
		fetwfeWithSimulatedData(sim, gls = FALSE, lambda_selection = "bic")
	)
	expect_false(fit_fetwfe_nogls$calc_ses)
	expect_true(fit_fetwfe_nogls$att_selected)
	expect_identical(
		names(fit_fetwfe_nogls$catt_hats),
		as.character(fit_fetwfe_nogls$catt_df$cohort)
	)
	expect_identical(
		rownames(fit_fetwfe_nogls$catt_df),
		as.character(seq_len(nrow(fit_fetwfe_nogls$catt_df)))
	)

	coefs_rd <- genCoefs(
		G = 2,
		T = 4,
		d = 3,
		density = 0.8,
		eff_size = 2,
		seed = 42
	)
	sim_rd <- simulateData(
		coefs_rd,
		N = 8,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = FALSE,
		seed = 42
	)
	fit_etwfe_rd <- suppressWarnings(
		etwfeWithSimulatedData(sim_rd, add_ridge = TRUE)
	)
	expect_false(fit_etwfe_rd$calc_ses)
	expect_identical(
		names(fit_etwfe_rd$catt_hats),
		as.character(fit_etwfe_rd$catt_df$cohort)
	)
	expect_identical(
		rownames(fit_etwfe_rd$catt_df),
		as.character(seq_len(nrow(fit_etwfe_rd$catt_df)))
	)

	df_collinear <- sim$pdata
	df_collinear$x_dup <- df_collinear[[sim$covs[1]]]
	fit_twfe_rd <- suppressWarnings(
		twfeCovs(
			pdata = df_collinear,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			covs = c(sim$covs, "x_dup"),
			response = sim$response,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			add_ridge = TRUE
		)
	)
	expect_false(fit_twfe_rd$calc_ses)
	expect_identical(
		names(fit_twfe_rd$catt_hats),
		as.character(fit_twfe_rd$catt_df$cohort)
	)
	expect_identical(
		rownames(fit_twfe_rd$catt_df),
		as.character(seq_len(nrow(fit_twfe_rd$catt_df)))
	)
})

test_that("catt_hats naming and default integer rownames(catt_df) hold under calc_ses = TRUE (#571)", {
	coefs <- genCoefs(
		G = 2,
		T = 4,
		d = 1,
		density = 0.8,
		eff_size = 2,
		seed = 42
	)
	sim <- simulateData(
		coefs,
		N = 24,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = TRUE,
		seed = 42
	)

	fit_fetwfe <- fetwfeWithSimulatedData(sim)
	expect_true(fit_fetwfe$calc_ses)
	expect_identical(
		names(fit_fetwfe$catt_hats),
		as.character(fit_fetwfe$catt_df$cohort)
	)
	expect_identical(
		rownames(fit_fetwfe$catt_df),
		as.character(seq_len(nrow(fit_fetwfe$catt_df)))
	)

	fit_twfe <- twfeCovsWithSimulatedData(sim)
	expect_true(fit_twfe$calc_ses)
	expect_identical(
		names(fit_twfe$catt_hats),
		as.character(fit_twfe$catt_df$cohort)
	)
	expect_identical(
		rownames(fit_twfe$catt_df),
		as.character(seq_len(nrow(fit_twfe$catt_df)))
	)
})

test_that("simultaneousCIs() error text says q = 1 rather than q >= 1 (#571)", {
	coefs <- genCoefs(
		G = 2,
		T = 4,
		d = 1,
		density = 0.8,
		eff_size = 2,
		seed = 42
	)
	sim <- simulateData(
		coefs,
		N = 24,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = TRUE,
		seed = 42
	)

	fit_q1 <- fetwfeWithSimulatedData(sim, q = 1)
	err <- tryCatch(
		{
			simultaneousCIs(fit_q1)
			NULL
		},
		error = function(e) conditionMessage(e)
	)
	expect_type(err, "character")
	expect_match(err, "made with q = 1", fixed = TRUE)
	expect_no_match(err, "q >= 1", fixed = TRUE)
})
