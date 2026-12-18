library(testthat)
library(fetwfe)

# generate_*_panel_data() live in helper-panel-fixture.R.

# Pre-rewrite per-unit-loop processCovs() baseline for equivalence tests.
processCovs_reference <- function(
	df,
	units,
	unit_var,
	times,
	time_var,
	covs,
	resp_var,
	T,
	verbose = FALSE
) {
	for (s in units) {
		df_s <- df[df[, unit_var] == s, ]
		if (nrow(df_s) != T || !setequal(df_s[, time_var], times)) {
			stop("balance violation")
		}
	}
	if (length(covs) == 0) {
		df <- df[, c(resp_var, time_var, unit_var)]
		df <- df[
			order(df[, unit_var], df[, time_var], decreasing = FALSE),
		]
		return(list(df = df, covs = covs))
	}
	d_orig <- length(covs)
	covs_to_keep <- character()
	first_time_val <- times[1]
	for (cov_name in covs) {
		is_valid_cov <- TRUE
		for (s in units) {
			val_first_period <- df[
				(df[, unit_var] == s) & (df[, time_var] == first_time_val),
				cov_name
			]
			if (length(val_first_period) != 1 || is.na(val_first_period)) {
				is_valid_cov <- FALSE
				break
			}
		}
		if (is_valid_cov) {
			covs_to_keep <- c(covs_to_keep, cov_name)
		}
	}
	suppressWarnings({
		if (length(covs_to_keep) < d_orig && length(covs_to_keep) > 0) {
			warning("ref na warning")
		} else if (length(covs_to_keep) == 0 && d_orig > 0) {
			warning("ref na warning")
		}
	})
	covs <- covs_to_keep
	d <- length(covs)
	if (d > 0) {
		covs_to_remove_const <- character()
		df_temp_const_check <- df
		for (s in units) {
			first_period_rows_s_idx <- which(
				(df_temp_const_check[, unit_var] == s) &
					(df_temp_const_check[, time_var] == first_time_val)
			)
			stopifnot(length(first_period_rows_s_idx) == 1)
			cov_values_s_first_period <- df_temp_const_check[
				first_period_rows_s_idx,
				covs,
				drop = FALSE
			]
			for (t_idx in seq_along(times)) {
				current_rows_s_t_idx <- which(
					(df_temp_const_check[, unit_var] == s) &
						(df_temp_const_check[, time_var] == times[t_idx])
				)
				stopifnot(length(current_rows_s_t_idx) == 1)
				df_temp_const_check[
					current_rows_s_t_idx,
					covs
				] <- cov_values_s_first_period
			}
		}
		for (cov_name in covs) {
			first_period_vals_for_cov <- sapply(units, function(u) {
				df_temp_const_check[
					(df_temp_const_check[, unit_var] == u) &
						(df_temp_const_check[, time_var] == first_time_val),
					cov_name
				]
			})
			if (length(unique(first_period_vals_for_cov)) == 1) {
				covs_to_remove_const <- c(covs_to_remove_const, cov_name)
			}
		}
		covs <- covs[!(covs %in% covs_to_remove_const)]
		suppressWarnings({
			if (length(covs_to_remove_const) > 0 && length(covs) == 0) {
				warning("ref const warning")
			} else if (length(covs_to_remove_const) > 0) {
				warning("ref const warning")
			}
		})
		d <- length(covs)
	}
	df <- df[, c(resp_var, time_var, unit_var, covs), drop = FALSE]
	if (d > 0) {
		for (s in units) {
			first_period_rows_s_idx <- which(
				(df[, unit_var] == s) & (df[, time_var] == first_time_val)
			)
			covs_s_first_period_vals <- df[
				first_period_rows_s_idx,
				covs,
				drop = FALSE
			]
			for (t_val in times) {
				ind_s_t <- (df[, unit_var] == s) & (df[, time_var] == t_val)
				stopifnot(sum(ind_s_t) == 1)
				df[ind_s_t, covs] <- covs_s_first_period_vals
			}
		}
	}
	df <- df[order(df[, unit_var], df[, time_var], decreasing = FALSE), ]
	list(df = df, covs = covs)
}

test_that("etwfe returns expected output structure with valid input", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)

	expect_type(result, "list")

	expected_names <- c(
		"att_hat",
		"att_se",
		"catt_hats",
		"catt_ses",
		"catt_df",
		"beta_hat",
		"treat_inds",
		"treat_int_inds",
		"sig_eps_sq",
		"sig_eps_c_sq",
		"X_ints",
		"y",
		"X_final",
		"y_final",
		"N",
		"T",
		"R",
		"d",
		"p"
	)
	for (nm in expected_names) {
		expect_true(nm %in% names(result))
	}

	expect_s3_class(result$catt_df, "data.frame")
	expect_true(all(
		c("cohort", "estimate", "se", "ci_low", "ci_high") %in%
			colnames(result$catt_df)
	))
})

test_that("etwfe errors when pdata is not a data.frame", {
	expect_error(
		etwfe(
			pdata = "not a data.frame",
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y"
		),
		"pdata must be a data frame"
	)
})

test_that("etwfe errors when time_var is not integer", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)
	df$time <- as.character(df$time)

	expect_error(
		etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y"
		),
		"time_var column 'time' must be integer"
	)
})

test_that("etwfe errors when unit_var is not character", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)
	df$unit <- as.factor(df$unit)

	expect_error(
		etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y"
		),
		"unit_var column 'unit' must be character"
	)
})

test_that("etwfe errors when treatment is not integer", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)
	df$treatment <- as.character(df$treatment)

	expect_error(
		etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y"
		),
		"treatment column 'treatment' must be integer"
	)
})

test_that("etwfe errors when treatment has values other than 0/1", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)
	df$treatment[1] <- 2L

	expect_error(
		etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y"
		),
		"treatment column 'treatment' must contain only 0/1"
	)
})

test_that("etwfe errors when a covariate column is missing", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)
	df <- df[, !(names(df) %in% "cov2")]

	expect_error(
		etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y"
		),
		"covs contains name\\(s\\) not in pdata"
	)
})

test_that("etwfe errors when response is not numeric", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)
	df$y <- as.character(df$y)

	expect_error(
		etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y"
		),
		"response column 'y' must be numeric or integer"
	)
})

test_that("etwfe warns when alpha > 0.5", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)

	expect_warning(
		etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			alpha = 0.6,
			verbose = FALSE
		),
		"Provided alpha > 0.5"
	)
})

test_that("etwfe errors when all units are treated in the first period", {
	df <- data.frame(
		time = rep(1:5, times = 5),
		unit = rep(sprintf("unit%02d", 1:5), each = 5),
		treatment = rep(1L, 25),
		cov1 = rnorm(25),
		cov2 = runif(25),
		y = rnorm(25)
	)

	expect_error(
		suppressWarnings(etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			verbose = FALSE
		)),
		"All units were treated in the first time period or no units remain after filtering; estimating treatment effects is not possible"
	)
})

test_that("etwfe errors with a panel having no never-treated units when allow_no_never_treated = FALSE", {
	df_bad <- generate_bad_panel_data(N = 30, T = 10, seed = 123)

	expect_error(
		suppressWarnings(etwfe(
			pdata = df_bad,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			verbose = FALSE,
			allow_no_never_treated = FALSE
		)),
		"allow_no_never_treated"
	)
})

test_that("etwfe errors when data has fewer than 4 rows", {
	df <- data.frame(
		time = as.integer(1:3),
		unit = as.character(c("u1", "u2", "u3")),
		treatment = as.integer(c(0, 0, 0)),
		cov1 = rnorm(3),
		cov2 = runif(3),
		y = rnorm(3)
	)

	expect_error(
		etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y"
		),
		"pdata must have at least 4 rows"
	)
})

test_that("etwfe returns att_se", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)

	result1 <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)

	expect_true(result1$calc_ses)
	expect_false(is.na(result1$att_se))
})

test_that("etwfe warns when all covariates are removed due to constant values", {
	skip_if_not_installed("lme4")
	df_const <- generate_panel_data(N = 30, T = 5, R = 2, seed = 101)
	df_const$cov1 <- 1
	df_const$cov2 <- 1

	expect_warning(
		etwfe(
			pdata = df_const,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			verbose = FALSE
		),
		regexp = "All remaining covariates were removed because they were constant across units",
		fixed = TRUE
	)
})

test_that("etwfe returns a valid numeric overall ATT", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 202)

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
})

test_that("etwfe works on a minimal valid dataset", {
	df_min <- generate_minimal_panel_data(include_cov1 = FALSE)

	result <- etwfe(
		pdata = df_min,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
	)

	expect_type(result$att_hat, "double")
	expect_false(is.na(result$att_hat))
})

test_that("minimal data set requires provided noise variance", {
	df_min <- generate_minimal_panel_data(include_cov1 = FALSE)

	expect_error(
		etwfe(
			pdata = df_min,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			verbose = FALSE
		),
		"Not enough units available to estimate the noise variance."
	)
})

test_that("etwfe works on only two cohorts", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 10, R = 2, seed = 202)

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)

	expect_type(result$att_hat, "double")
	expect_false(is.na(result$att_hat))
})

test_that("single treated cohort (G = 1) is supported", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 10, R = 1, seed = 202)

	res <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)
	expect_s3_class(res, "fetwfe_etwfe")
	expect_equal(res$G, 1)
	expect_true(is.finite(res$att_hat))
})

test_that("Overall ATT standard error is non-negative", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 303)

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1
	)

	expect_true(is.numeric(result$att_se))
	expect_true(result$att_se >= 0)
})

test_that("Cohort-specific standard errors are computed correctly", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 505)

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1
	)

	expect_true(is.numeric(result$catt_ses))
	expect_equal(length(result$catt_ses), result$R)
	expect_true(all(result$catt_ses >= 0))
})

test_that("Estimator works with no covariates", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 606)

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		verbose = TRUE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1
	)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
	expect_true(is.numeric(result$att_se))
	expect_true(result$att_se >= 0)
	expect_equal(result$d, 0)
})

test_that("processCovs handles empty covariate vector correctly", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 707)

	res <- processCovs(
		df = df,
		units = unique(df$unit),
		unit_var = "unit",
		times = sort(unique(df$time)),
		time_var = "time",
		covs = character(0),
		resp_var = "y",
		T = 5,
		verbose = TRUE
	)

	expect_true(is.data.frame(res$df))
	expect_equal(length(res$covs), 0)
})

test_that("processCovs vectorized output matches reference implementation", {
	set.seed(20260519)
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 20260519)
	units <- unique(df$unit)
	times <- sort(unique(df$time))

	live <- processCovs(
		df = df,
		units = units,
		unit_var = "unit",
		times = times,
		time_var = "time",
		covs = c("cov1", "cov2"),
		resp_var = "y",
		T = 5L,
		verbose = FALSE
	)
	ref <- processCovs_reference(
		df = df,
		units = units,
		unit_var = "unit",
		times = times,
		time_var = "time",
		covs = c("cov1", "cov2"),
		resp_var = "y",
		T = 5L,
		verbose = FALSE
	)

	rownames(live$df) <- NULL
	rownames(ref$df) <- NULL
	expect_equal(live$df, ref$df, tolerance = 1e-10)
	expect_equal(live$covs, ref$covs)
})

test_that("processCovs vectorized output matches reference with non-lex-sortable unit IDs", {
	# Keep units in unsorted insertion order so a broadcast re-sort is observable.
	unit_order <- c("Alpha", "delta", "Bravo", "charlie")
	T_n <- 4L
	times_vals <- seq_len(T_n)
	# Distinct first-period cov1 values vary over time so a misaligned broadcast
	# changes cell values (and cov1 avoids the constant-across-units drop).
	first_vals <- c(Alpha = 10, delta = 20, Bravo = 30, charlie = 40)
	df_nonlex <- do.call(
		rbind,
		lapply(unit_order, function(u) {
			data.frame(
				time = as.integer(times_vals),
				unit = as.character(u),
				cov1 = first_vals[[u]] + times_vals,
				y = as.numeric(first_vals[[u]] * 100 + times_vals),
				stringsAsFactors = FALSE
			)
		})
	)
	units <- unit_order
	times <- sort(unique(df_nonlex$time))

	live <- processCovs(
		df = df_nonlex,
		units = units,
		unit_var = "unit",
		times = times,
		time_var = "time",
		covs = "cov1",
		resp_var = "y",
		T = T_n,
		verbose = FALSE
	)
	ref <- processCovs_reference(
		df = df_nonlex,
		units = units,
		unit_var = "unit",
		times = times,
		time_var = "time",
		covs = "cov1",
		resp_var = "y",
		T = T_n,
		verbose = FALSE
	)

	rownames(live$df) <- NULL
	rownames(ref$df) <- NULL
	expect_equal(live$df, ref$df, tolerance = 1e-10)
	expect_equal(live$covs, ref$covs)
	expect_equal(live$covs, "cov1")
})

test_that("etwfeWithSimulatedData end-to-end unchanged after processCovs rewrite", {
	set.seed(20260519)
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 20260519
	)
	sim <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 20260519
	)
	res <- etwfeWithSimulatedData(sim)
	# Smoke check (finiteness only); equivalence is checked against reference above.
	expect_true(is.finite(res$att_hat))
	expect_true(is.finite(res$att_se))
	expect_gt(res$att_se, 0)
	expect_true(all(is.finite(res$catt_hats)))
	expect_true(all(is.finite(res$catt_ses)))
})

test_that("Overall and cohort-specific treatment effects are valid", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 808)

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1
	)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
	expect_true(is.numeric(result$catt_hats))
	expect_equal(length(result$catt_hats), result$R)
	expect_true(all(!is.na(result$catt_hats)))
})

test_that("Estimator works with no covariates again", {
	skip_if_not_installed("dplyr")
	skip_if_not_installed("lme4")
	set.seed(123456L)

	tmax = 5
	imax = 30
	nlvls = 5

	dat =
		expand.grid(time = 1:tmax, id = 1:imax) |>
		within({
			cohort = rep(1:nlvls, each = imax / nlvls)[id]
			effect = NA
			first_treat = NA

			for (lvls in 1:nlvls) {
				effect = ifelse(cohort == lvls, sample(2:10, 1), effect)
				first_treat = ifelse(cohort == lvls, lvls + 1, first_treat)
			}

			first_treat = ifelse(first_treat > tmax, Inf, first_treat)
			treat = time >= first_treat
			rel_time = time - first_treat
			y = id +
				time +
				ifelse(treat, effect * rel_time, 0) +
				rnorm(imax * tmax)

			rm(lvls, cohort, effect)
		})

	time_var <- "time"
	unit_var <- "unit"
	treatment <- "treated"
	covs <- c()
	response <- "response"

	pdata <- dat |>
		dplyr::mutate(
			{{ unit_var }} := as.character(id),
			{{ treatment }} := as.integer(treat),
			{{ response }} := y
		) |>
		dplyr::select(
			{{ time_var }},
			{{ unit_var }},
			{{ treatment }},
			{{ response }}
		)

	result <- etwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treated",
		response = "response",
	)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
	expect_true(result$att_hat != 0)
	expect_true(is.numeric(result$att_se))
	expect_true(result$att_se > 0)
	expect_equal(result$d, 0)
})

test_that("adding ridge regularization to etwfe works", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 202)

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE,
		add_ridge = TRUE
	)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE,
		add_ridge = TRUE
	)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
})

test_that("data application works with ridge penalty", {
	skip_on_cran()
	skip_if_not_installed("bacondecomp")
	set.seed(23451)

	library(bacondecomp)

	data(divorce)

	# Supply precomputed variance components to skip REML.
	res <- suppressWarnings(etwfe(
		pdata = divorce[divorce$sex == 2, ],
		time_var = "year",
		unit_var = "st",
		treatment = "changed",
		covs = c("murderrate", "lnpersinc", "afdcrolls"),
		response = "suiciderate_elast_jag",
		sig_eps_sq = 0.0344,
		sig_eps_c_sq = 0.1507,
		verbose = TRUE,
		add_ridge = TRUE
	))

	expect_true(is.numeric(res$att_hat))
	expect_false(is.na(res$att_hat))
})

test_that("processFactors processes factor covariates correctly", {
	set.seed(987)
	df <- data.frame(
		cov1 = rnorm(10),
		cov2 = factor(sample(c("A", "B", "C"), 10, replace = TRUE))
	)
	res <- processFactors(df, c("cov1", "cov2"))

	expect_true(!("cov2" %in% colnames(res$pdata)))

	expect_true(!("cov2" %in% res$covs))
	expect_true(any(grepl("cov2_", res$covs)))

	expected_dummies <- nlevels(df$cov2) - 1
	expect_equal(length(res$covs), 1 + expected_dummies)
})

test_that("etwfe handles factor covariates appropriately", {
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)

	set.seed(123)
	df$cov2 <- factor(sample(c("A", "B", "C"), nrow(df), replace = TRUE))

	result <- etwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1
	)

	expect_equal(result$d, 3)

	pf_res <- processFactors(df, c("cov1", "cov2"))
	expect_true(!("cov2" %in% pf_res$covs))
	expect_true(any(grepl("cov2_", pf_res$covs)))
})

test_that("tibbles work as input to etwfe", {
	skip_if_not_installed("lme4")
	skip_if_not_installed("tibble")
	df <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)

	result <- etwfe(
		pdata = tibble::as_tibble(df),
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)

	expect_type(result, "list")

	expected_names <- c(
		"att_hat",
		"att_se",
		"catt_hats",
		"catt_ses",
		"catt_df",
		"beta_hat",
		"treat_inds",
		"treat_int_inds",
		"sig_eps_sq",
		"sig_eps_c_sq",
		"X_ints",
		"y",
		"X_final",
		"y_final",
		"N",
		"T",
		"R",
		"d",
		"p"
	)
	for (nm in expected_names) {
		expect_true(nm %in% names(result))
	}

	expect_s3_class(result$catt_df, "data.frame")
	expect_true(all(
		c("cohort", "estimate", "se", "ci_low", "ci_high") %in%
			colnames(result$catt_df)
	))
})

test_that("etwfe throws error when a cohort contains fewer than d + 1 units", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 123)

	expect_error(
		etwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			verbose = FALSE
		),
		"At least one cohort contains fewer than d \\+ 1 units\\. The design matrix is rank-deficient\\. Calculating standard errors will not be possible, and estimating treatment effects is only possible using add_ridge = TRUE\\."
	)

	expect_warning(
		expect_warning(
			res <- etwfe(
				pdata = df,
				time_var = "time",
				unit_var = "unit",
				treatment = "treatment",
				covs = c("cov1", "cov2"),
				response = "y",
				verbose = FALSE,
				add_ridge = TRUE
			),
			"At least one cohort contains fewer than d \\+ 1 units\\. The design matrix is rank-deficient\\. Calculating standard errors will not be possible, and estimating treatment effects is only possible using add_ridge = TRUE\\."
		),
		"not invertible",
		fixed = TRUE
	)

	expect_false(res$calc_ses)
	expect_true(is.na(res$att_se))
	expect_true(!is.na(res$att_hat))
	expect_true(res$att_hat != 0)
})

test_that("etwfe surfaces p_value but not selected in catt_df", {
	set.seed(2026)
	sim <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
	# Continue the ambient RNG set above.
	dat <- simulateData(
		sim,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	res <- etwfeWithSimulatedData(dat, verbose = FALSE)

	expect_true("p_value" %in% colnames(res$catt_df))
	expect_false("selected" %in% colnames(res$catt_df))

	expect_true("att_p_value" %in% names(res))
	expect_false("att_selected" %in% names(res))
	expect_length(res$att_p_value, 1)

	non_na <- !is.na(res$catt_df$p_value)
	expect_true(all(res$catt_df$p_value[non_na] >= 0))
	expect_true(all(res$catt_df$p_value[non_na] <= 1))
})

test_that("etwfe auto-truncates a panel with no never-treated units (default)", {
	skip_if_not_installed("lme4")
	df_bad <- generate_bad_panel_data(N = 200, T = 10, seed = 123)

	expect_warning(
		res <- etwfe(
			pdata = df_bad,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			verbose = FALSE
		),
		"auto-truncated"
	)
	expect_s3_class(res, "fetwfe_etwfe")
	expect_true(is.finite(res$att_hat))
	expect_s3_class(res$catt_df, "data.frame")
})

test_that("etwfe cluster SE is finite and positive on an auto-truncated panel", {
	skip_if_not_installed("lme4")
	df_bad <- generate_bad_panel_data(N = 200, T = 10, seed = 123)

	expect_warning(
		res <- etwfe(
			pdata = df_bad,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			se_type = "cluster",
			allow_no_never_treated = TRUE,
			verbose = FALSE
		),
		"auto-truncated"
	)
	expect_s3_class(res, "fetwfe_etwfe")
	expect_true(is.finite(res$att_se))
	expect_false(is.na(res$att_se))
	expect_gt(res$att_se, 0)
})

test_that("etwfe errors cleanly when no-never-treated truncation would yield < 2 cohorts", {
	N <- 5
	T_periods <- 6
	r_single <- 4
	df_single <- data.frame(
		time = rep(seq_len(T_periods), times = N),
		unit = rep(paste0("u", seq_len(N)), each = T_periods),
		treatment = rep(
			c(rep(0L, r_single - 1L), rep(1L, T_periods - r_single + 1L)),
			times = N
		),
		cov1 = rep(rnorm(N, mean = 0), each = T_periods),
		cov2 = rep(rnorm(N, mean = 0), each = T_periods),
		y = rnorm(N * T_periods)
	)

	expect_error(
		suppressWarnings(etwfe(
			pdata = df_single,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			verbose = FALSE
		)),
		"treated cohort"
	)
})

test_that("etwfeWithSimulatedData() se_type omitted matches se_type = 'default'", {
	expect_se_type_omitted_matches_default(etwfeWithSimulatedData)
})

test_that("etwfe() se_type omitted matches se_type = 'default'", {
	expect_se_type_omitted_matches_default(estimator_fit_with_sim(etwfe))
})

test_that("etwfe se_type = 'cluster' returns finite SEs on a clean panel", {
	sim <- make_se_type_panel()
	res <- etwfeWithSimulatedData(sim, se_type = "cluster")
	expect_true(is.finite(res$att_se))
	expect_gt(res$att_se, 0)
	expect_true(all(is.finite(res$catt_ses)))
	expect_true(all(res$catt_ses > 0))
})

test_that("etwfe cluster-robust SE exceeds default SE under AR(1) shocks", {
	mk <- make_ar1_panel()
	res_def <- etwfeWithSimulatedData(mk, se_type = "default")
	res_cls <- etwfeWithSimulatedData(mk, se_type = "cluster")
	expect_true(is.finite(res_def$att_se))
	expect_true(is.finite(res_cls$att_se))
	expect_gt(res_def$att_se, 0)
	expect_gt(res_cls$att_se, res_def$att_se)
})

test_that("etwfe $se_type slot reflects the argument value", {
	sim <- make_se_type_panel()
	res_def <- etwfeWithSimulatedData(sim)
	res_cls <- etwfeWithSimulatedData(sim, se_type = "cluster")
	expect_identical(res_def$se_type, "default")
	expect_identical(res_cls$se_type, "cluster")
})
