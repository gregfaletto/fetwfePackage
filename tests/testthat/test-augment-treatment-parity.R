# Column-set parity between the auto-trim and pre-trimmed paths of
# `.augment_estimator_output()` (R/broom_methods.R): `idCohorts()` drops
# `treat_var`, so the auto-trim path must still keep `treatment` and extra
# user columns.
skip_on_cran()

if (!requireNamespace("broom", quietly = TRUE)) {
	testthat::skip("broom not installed")
}

.parity_fixture <- function(seed = 20260516) {
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = seed
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
	pdata <- sim$pdata

	# Force one never-treated unit into period-1 treatment (absorbing, so all
	# periods = 1) to trigger augment()'s auto-trim path.
	never_treated <- unique(
		pdata$unit[
			vapply(
				unique(pdata$unit),
				function(u) all(pdata$treatment[pdata$unit == u] == 0),
				logical(1)
			)
		]
	)
	testthat::skip_if(
		length(never_treated) == 0,
		"no never-treated units in fixture"
	)
	u_first <- never_treated[1]
	pdata$treatment[pdata$unit == u_first] <- 1L

	res <- suppressWarnings(fetwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = c("cov1", "cov2"),
		q = 0.5,
		verbose = FALSE
	))

	# Pre-trimmed panel skips auto-trim because nrow(pdata_pre) == nrow(X_ints).
	pdata_pre <- pdata[pdata$unit != u_first, , drop = FALSE]

	list(res = res, pdata = pdata, pdata_pre = pdata_pre, dropped = u_first)
}

test_that("augment auto-trim and no-trim paths return identical column sets", {
	skip_if_not_installed("lme4")
	fx <- .parity_fixture()

	aug_auto <- suppressWarnings(broom::augment(fx$res, data = fx$pdata))
	aug_pre <- broom::augment(fx$res, data = fx$pdata_pre)

	expect_equal(sort(names(aug_auto)), sort(names(aug_pre)))

	expect_true("treatment" %in% names(aug_auto))
	expect_true("treatment" %in% names(aug_pre))

	expect_equal(nrow(aug_auto), fx$res$N * fx$res$T)
	expect_false(fx$dropped %in% aug_auto$unit)
})

test_that("augment column parity holds for etwfe and betwfe on auto-trim path", {
	skip_if_not_installed("lme4")
	fx <- .parity_fixture()

	res_etwfe <- suppressWarnings(etwfe(
		pdata = fx$pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = c("cov1", "cov2"),
		verbose = FALSE
	))
	aug_etwfe_auto <- suppressWarnings(broom::augment(
		res_etwfe,
		data = fx$pdata
	))
	aug_etwfe_pre <- broom::augment(res_etwfe, data = fx$pdata_pre)
	expect_equal(sort(names(aug_etwfe_auto)), sort(names(aug_etwfe_pre)))
	expect_true("treatment" %in% names(aug_etwfe_auto))
	expect_false(fx$dropped %in% aug_etwfe_auto$unit)

	res_betwfe <- suppressWarnings(betwfe(
		pdata = fx$pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = c("cov1", "cov2"),
		q = 0.5,
		verbose = FALSE
	))
	aug_betwfe_auto <- suppressWarnings(broom::augment(
		res_betwfe,
		data = fx$pdata
	))
	aug_betwfe_pre <- broom::augment(res_betwfe, data = fx$pdata_pre)
	expect_equal(sort(names(aug_betwfe_auto)), sort(names(aug_betwfe_pre)))
	expect_true("treatment" %in% names(aug_betwfe_auto))
	expect_false(fx$dropped %in% aug_betwfe_auto$unit)
})

test_that("augment auto-trim path preserves extra user columns", {
	skip_if_not_installed("lme4")
	fx <- .parity_fixture()

	pdata <- fx$pdata
	pdata$state_name <- paste0("state_", pdata$unit)
	unit_levels <- unique(pdata$unit)
	pdata$panel_id <- match(pdata$unit, unit_levels) * 10L

	aug_auto <- suppressWarnings(broom::augment(fx$res, data = pdata))

	expect_true("state_name" %in% names(aug_auto))
	expect_true("panel_id" %in% names(aug_auto))
	expect_equal(aug_auto$state_name, paste0("state_", aug_auto$unit))
	expect_equal(aug_auto$panel_id, match(aug_auto$unit, unit_levels) * 10L)

	expect_false(fx$dropped %in% aug_auto$unit)
	expect_false(paste0("state_", fx$dropped) %in% aug_auto$state_name)
})
