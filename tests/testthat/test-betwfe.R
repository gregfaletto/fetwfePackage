library(testthat)
library(fetwfe)

# generate_*_panel_data() live in helper-panel-fixture.R.

test_that("betwfe returns expected output structure with valid input", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data()

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		q = 0.5,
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
		"lambda.max",
		"lambda.max_model_size",
		"lambda.min",
		"lambda.min_model_size",
		"lambda_star",
		"lambda_star_model_size",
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

test_that("betwfe errors when pdata is not a data.frame", {
	expect_error(
		betwfe(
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

test_that("betwfe errors when time_var is not integer", {
	df <- generate_panel_data()
	df$time <- as.character(df$time)

	expect_error(
		betwfe(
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

test_that("betwfe errors when unit_var is not character", {
	df <- generate_panel_data()
	df$unit <- as.factor(df$unit)

	expect_error(
		betwfe(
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

test_that("betwfe errors when treatment is not integer", {
	df <- generate_panel_data()
	df$treatment <- as.character(df$treatment)

	expect_error(
		betwfe(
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

test_that("betwfe errors when treatment has values other than 0/1", {
	df <- generate_panel_data()
	df$treatment[1] <- 2L

	expect_error(
		betwfe(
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

test_that("betwfe errors when a covariate column is missing", {
	df <- generate_panel_data()
	df <- df[, !(names(df) %in% "cov2")]

	expect_error(
		betwfe(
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

test_that("betwfe errors when response is not numeric", {
	df <- generate_panel_data()
	df$y <- as.character(df$y)

	expect_error(
		betwfe(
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

test_that("betwfe warns when alpha > 0.5", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data()

	expect_warning(
		betwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			alpha = 0.6,
			lambda_selection = "bic",
			verbose = FALSE
		),
		"Provided alpha > 0.5"
	)
})

test_that("betwfe errors when all units are treated in the first period", {
	df <- data.frame(
		time = rep(1:5, times = 5),
		unit = rep(sprintf("unit%02d", 1:5), each = 5),
		treatment = rep(1L, 25),
		cov1 = rnorm(25),
		cov2 = runif(25),
		y = rnorm(25)
	)

	expect_error(
		suppressWarnings(betwfe(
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

test_that("betwfe errors with a panel having no never-treated units when allow_no_never_treated = FALSE", {
	df_bad <- generate_bad_panel_data(N = 30, T = 10, seed = 123)

	expect_error(
		suppressWarnings(betwfe(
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

test_that("betwfe errors when data has fewer than 4 rows", {
	df <- data.frame(
		time = as.integer(1:3),
		unit = as.character(c("u1", "u2", "u3")),
		treatment = as.integer(c(0, 0, 0)),
		cov1 = rnorm(3),
		cov2 = runif(3),
		y = rnorm(3)
	)

	expect_error(
		betwfe(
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

test_that("betwfe returns expected output when lambda parameters are supplied", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 456)

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		# Custom lambda grid applies on the BIC path; CV builds its own.
		lambda_selection = "bic",
		lambda.max = 5,
		lambda.min = 0.5,
		nlambda = 50,
		verbose = FALSE
	)

	expect_true(is.numeric(result$lambda.max))
	expect_true(is.numeric(result$lambda.min))
	expect_true(result$lambda.max_model_size >= 0)
})

test_that("betwfe returns att_se for q < 1 and att_se is NA for q >= 1", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 789)

	result1 <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		q = 0.5,
		verbose = FALSE
	)
	expect_true(result1$calc_ses)
	expect_false(is.na(result1$att_se))

	result2 <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		q = 1,
		verbose = FALSE
	)
	expect_false(result2$calc_ses)
	expect_true(is.na(result2$att_se))
})

test_that("betwfe warns when all covariates are removed due to constant values", {
	skip_if_not_installed("lme4")
	df_const <- generate_panel_data(N = 30, T = 10, R = 9, seed = 101)
	df_const$cov1 <- 1
	df_const$cov2 <- 1

	expect_warning(
		betwfe(
			pdata = df_const,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			lambda_selection = "bic",
			verbose = FALSE
		),
		regexp = "All remaining covariates were removed because they were constant across units",
		fixed = TRUE
	)
})

test_that("betwfe returns a valid numeric overall ATT", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 5, R = 3, seed = 202)

	result <- betwfe(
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

test_that("betwfe works on a minimal valid dataset", {
	df_min <- generate_minimal_panel_data()

	result <- betwfe(
		pdata = df_min,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1"),
		response = "y",
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
	)

	expect_type(result$att_hat, "double")
	expect_false(is.na(result$att_hat))
})

test_that("minimal data set requires provided noise variance", {
	df_min <- generate_minimal_panel_data()

	expect_error(
		betwfe(
			pdata = df_min,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1"),
			response = "y",
			verbose = FALSE
		),
		"Not enough units available to estimate the noise variance."
	)
})

test_that("betwfe works on only two cohorts", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 10, R = 2, seed = 202)

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		lambda_selection = "bic",
		verbose = FALSE
	)

	expect_type(result$att_hat, "double")
	expect_false(is.na(result$att_hat))
})

test_that("single treated cohort (G = 1) is supported", {
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 10, R = 1, seed = 202)

	res <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		lambda_selection = "bic",
		verbose = FALSE
	)
	expect_s3_class(res, "betwfe")
	expect_equal(res$G, 1)
	expect_true(is.finite(res$att_hat))
})

test_that("Overall ATT standard error is non-negative for q < 1", {
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 303)

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		q = 0.5,
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1
	)

	expect_true(is.numeric(result$att_se))
	expect_true(result$att_se >= 0)
})

test_that("Overall ATT standard error is NA for q >= 1", {
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 404)

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		q = 1,
		lambda_selection = "bic",
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1
	)

	expect_true(is.na(result$att_se))
})

test_that("Cohort-specific standard errors are computed correctly", {
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 505)

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		q = 0.5,
		lambda_selection = "bic",
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1
	)

	expect_true(is.numeric(result$catt_ses))
	expect_equal(length(result$catt_ses), result$R)
	expect_true(all(result$catt_ses >= 0))
})

test_that("Estimator works with no covariates", {
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 606)

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		q = 0.5,
		lambda_selection = "bic",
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
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 707)

	res <- processCovs(
		df = df,
		units = unique(df$unit),
		unit_var = "unit",
		times = sort(unique(df$time)),
		time_var = "time",
		covs = character(0),
		resp_var = "y",
		T = 10,
		verbose = TRUE
	)

	expect_true(is.data.frame(res$df))
	expect_equal(length(res$covs), 0)
})

test_that("Overall and cohort-specific treatment effects are valid", {
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 808)

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		q = 0.5,
		lambda_selection = "bic",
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

	result <- betwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treated",
		response = "response",
		q = 0.5
	)

	expect_true(is.numeric(result$att_hat))
	expect_false(is.na(result$att_hat))
	expect_true(result$att_hat != 0)
	expect_true(is.numeric(result$att_se))
	expect_true(result$att_se > 0)
	expect_equal(result$d, 0)
})

test_that("adding ridge regularization to fetwfe works", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 202)

	result <- betwfe(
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

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE,
		add_ridge = TRUE,
		q = 0.5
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
	res <- suppressWarnings(betwfe(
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

test_that("betwfe handles factor covariates appropriately", {
	df <- generate_panel_data(N = 30, T = 10, R = 9, seed = 123)

	set.seed(123)
	df$cov2 <- factor(sample(c("A", "B", "C"), nrow(df), replace = TRUE))

	result <- betwfe(
		pdata = df,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		q = 0.5,
		lambda_selection = "bic",
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 1
	)

	expect_equal(result$d, 3)

	pf_res <- processFactors(df, c("cov1", "cov2"))
	expect_true(!("cov2" %in% pf_res$covs))
	expect_true(any(grepl("cov2_", pf_res$covs)))
})

test_that("tibbles work as input to betwfe", {
	skip_if_not_installed("lme4")
	skip_if_not_installed("tibble")
	df <- generate_panel_data()

	result <- betwfe(
		pdata = tibble::as_tibble(df),
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		q = 0.5,
		lambda_selection = "bic",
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
		"lambda.max",
		"lambda.max_model_size",
		"lambda.min",
		"lambda.min_model_size",
		"lambda_star",
		"lambda_star_model_size",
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

# Shared simulated betwfe fixture for S3 method tests.
.s3_betwfe_cache <- new.env(parent = emptyenv())
.s3_betwfe_fixture <- function() {
	if (!exists("fit", envir = .s3_betwfe_cache, inherits = FALSE)) {
		coefs <- genCoefs(
			G = 3,
			T = 6,
			d = 2,
			density = 0.5,
			eff_size = 2,
			seed = 20260510
		)
		sim <- simulateData(
			coefs,
			N = 120,
			sig_eps_sq = 1,
			sig_eps_c_sq = 1,
			seed = 20260510
		)
		assign("fit", betwfeWithSimulatedData(sim), envir = .s3_betwfe_cache)
	}
	get("fit", envir = .s3_betwfe_cache, inherits = FALSE)
}

test_that("betwfe() returns an object of class 'betwfe'", {
	res <- .s3_betwfe_fixture()
	expect_s3_class(res, "betwfe")
	expect_type(res, "list")
	expect_true("alpha" %in% names(res))
	expect_equal(res$alpha, 0.05)
})

test_that("print.betwfe writes the expected sections", {
	res <- .s3_betwfe_fixture()
	out <- capture.output(print(res))
	joined <- paste(out, collapse = "\n")
	expect_match(joined, "Bridge-Penalized Extended Two-Way Fixed Effects")
	expect_match(joined, "Overall Average Treatment Effect")
	expect_match(joined, "Cohort Average Treatment Effects")
	expect_match(joined, "Model Details")
	expect_match(joined, "Lambda\\*")
})

test_that("summary.betwfe returns documented fields and renders cleanly", {
	res <- .s3_betwfe_fixture()
	s <- summary(res)
	expect_s3_class(s, "summary.betwfe")
	expect_true(all(c("att", "catt", "model_info", "alpha") %in% names(s)))
	expect_named(s$att, c("estimate", "se", "p_value"))
	expect_s3_class(s$catt, "data.frame")
	expect_true(
		all(
			c("N", "T", "R", "d", "p", "lambda_star", "model_size") %in%
				names(s$model_info)
		)
	)

	out <- capture.output(print(s))
	joined <- paste(out, collapse = "\n")
	expect_match(joined, "Summary of Bridge-Penalized")
	expect_match(joined, "Overall ATT")
})

test_that("coef.betwfe returns the beta_hat vector", {
	res <- .s3_betwfe_fixture()
	expect_identical(coef(res), res$beta_hat)
})

test_that("print.betwfe show_internal = TRUE displays internal details", {
	res <- .s3_betwfe_fixture()
	out <- capture.output(print(res, show_internal = TRUE))
	joined <- paste(out, collapse = "\n")
	expect_match(joined, "Internal Details")
	expect_match(joined, "X dims")
	expect_match(joined, "y length")
	expect_match(joined, "SEs computed")
	expect_match(joined, "X dims +: \\d+ x \\d+")
	expect_match(joined, "y length +: \\d+")
	expect_match(joined, "SEs computed: (TRUE|FALSE)")
})

.sparse_betwfe_cache <- new.env(parent = emptyenv())
.sparse_betwfe_fixture <- function() {
	if (!exists("fit", envir = .sparse_betwfe_cache, inherits = FALSE)) {
		had_seed <- exists(
			".Random.seed",
			envir = globalenv(),
			inherits = FALSE
		)
		if (had_seed) {
			old_seed <- get(
				".Random.seed",
				envir = globalenv(),
				inherits = FALSE
			)
		}
		on.exit(
			{
				if (had_seed) {
					assign(".Random.seed", old_seed, envir = globalenv())
				} else if (
					exists(
						".Random.seed",
						envir = globalenv(),
						inherits = FALSE
					)
				) {
					rm(".Random.seed", envir = globalenv())
				}
			},
			add = TRUE
		)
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
		assign(
			"fit",
			betwfeWithSimulatedData(dat, verbose = FALSE),
			envir = .sparse_betwfe_cache
		)
	}
	get("fit", envir = .sparse_betwfe_cache, inherits = FALSE)
}

test_that("betwfe surfaces p_value and selected in catt_df", {
	res <- .sparse_betwfe_fixture()

	expect_true("p_value" %in% colnames(res$catt_df))
	expect_true("selected" %in% colnames(res$catt_df))
	expect_type(res$catt_df$p_value, "double")
	expect_type(res$catt_df$selected, "logical")

	expect_true("att_p_value" %in% names(res))
	expect_true("att_selected" %in% names(res))
	expect_type(res$att_selected, "logical")
	expect_length(res$att_p_value, 1)
	expect_length(res$att_selected, 1)

	non_na <- !is.na(res$catt_df$p_value)
	expect_true(all(res$catt_df$p_value[non_na] >= 0))
	expect_true(all(res$catt_df$p_value[non_na] <= 1))
	expect_identical(
		res$catt_df$selected,
		res$catt_df[["estimate"]] != 0
	)
	expect_true(all(is.na(res$catt_df$p_value[!res$catt_df$selected])))
})

test_that("betwfe produces at least one selected-out cohort in a sparse simulation", {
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
	# Pin to BIC because CV is less likely to select out a cohort on this panel.
	res <- betwfeWithSimulatedData(
		dat,
		verbose = FALSE,
		lambda_selection = "bic"
	)

	expect_gt(sum(res$catt_df[["estimate"]] == 0), 0)
})

test_that("order_by = 'pvalue' sorts CATT by ascending p_value with NAs last", {
	res <- .sparse_betwfe_fixture()

	output_lines <- capture.output(print(res, order_by = "pvalue"))

	# Match the CATT header regardless of the band label suffix.
	header_idx <- grep(
		"Cohort Average Treatment Effects \\(CATT\\)",
		output_lines
	)
	expect_length(header_idx, 1)

	end_idx <- grep("^$|Model Details:", output_lines)
	end_idx <- end_idx[end_idx > header_idx][1]
	cohort_rows <- output_lines[(header_idx + 2):(end_idx - 1)]

	expected_order <- order(
		res$catt_df$p_value,
		na.last = TRUE
	)
	expected_cohorts <- as.character(
		res$catt_df$cohort[expected_order]
	)

	first_tokens <- vapply(
		strsplit(trimws(cohort_rows), "\\s+"),
		`[`,
		character(1),
		1
	)
	expect_equal(first_tokens, expected_cohorts)
})

test_that("betwfe auto-truncates a panel with no never-treated units (default)", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	df_bad <- generate_bad_panel_data(N = 200, T = 10, seed = 123)

	expect_warning(
		res <- betwfe(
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
	expect_s3_class(res, "betwfe")
	expect_true(is.finite(res$att_hat))
	expect_s3_class(res$catt_df, "data.frame")
})

test_that("betwfe errors cleanly when no-never-treated truncation would yield < 2 cohorts", {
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
		suppressWarnings(betwfe(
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

test_that("betwfeWithSimulatedData() se_type omitted matches se_type = 'default'", {
	expect_se_type_omitted_matches_default(
		betwfeWithSimulatedData,
		lambda_selection = "bic"
	)
})

test_that("betwfe() se_type omitted matches se_type = 'default'", {
	expect_se_type_omitted_matches_default(
		estimator_fit_with_sim(betwfe),
		lambda_selection = "bic"
	)
})

test_that("betwfe se_type = 'cluster' returns finite SEs on a clean panel", {
	sim <- make_se_type_panel()
	res <- betwfeWithSimulatedData(
		sim,
		se_type = "cluster",
		lambda_selection = "bic"
	)
	expect_true(is.finite(res$att_se))
	expect_gt(res$att_se, 0)
	selected_ses <- res$catt_ses[res$catt_ses > 0]
	expect_true(length(selected_ses) >= 1)
	expect_true(all(is.finite(selected_ses)))
})

test_that("betwfe cluster-robust SE exceeds default SE under AR(1) shocks", {
	mk <- make_ar1_panel()
	res_def <- betwfeWithSimulatedData(
		mk,
		se_type = "default",
		lambda_selection = "bic"
	)
	res_cls <- betwfeWithSimulatedData(
		mk,
		se_type = "cluster",
		lambda_selection = "bic"
	)
	expect_true(is.finite(res_def$att_se))
	expect_true(is.finite(res_cls$att_se))
	expect_gt(res_def$att_se, 0)
	expect_gt(res_cls$att_se, res_def$att_se)
})

test_that("betwfe q >= 1 returns NA SE under both se_type values", {
	sim <- make_se_type_panel()
	res_def <- betwfeWithSimulatedData(
		sim,
		q = 1,
		se_type = "default",
		lambda_selection = "bic"
	)
	res_cls <- betwfeWithSimulatedData(
		sim,
		q = 1,
		se_type = "cluster",
		lambda_selection = "bic"
	)
	expect_true(is.na(res_def$att_se))
	expect_true(is.na(res_cls$att_se))
})

test_that("betwfe $se_type slot reflects the argument value", {
	sim <- make_se_type_panel()
	res_def <- betwfeWithSimulatedData(sim, lambda_selection = "bic")
	res_cls <- betwfeWithSimulatedData(
		sim,
		se_type = "cluster",
		lambda_selection = "bic"
	)
	expect_identical(res_def$se_type, "default")
	expect_identical(res_cls$se_type, "cluster")
})
