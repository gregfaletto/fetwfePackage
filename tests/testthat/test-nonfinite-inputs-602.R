coefs <- genCoefs(
	G = 3,
	T = 5,
	d = 2,
	density = 0.5,
	eff_size = 1,
	seed = 600
)
pd <- simulateData(
	coefs,
	N = 90,
	sig_eps_sq = 0.5,
	sig_eps_c_sq = 0.5,
	seed = 600
)$pdata

fit <- function(f, data = pd, covs = "cov1", ...) {
	f(
		pdata = data,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = covs,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		...
	)
}

first <- pd$unit == unique(pd$unit)[2] & pd$time == min(pd$time)
later <- pd$unit == unique(pd$unit)[2] & pd$time == max(pd$time)

test_that("Inf and -Inf in the response are rejected by name (#602)", {
	for (val in c(Inf, -Inf)) {
		d_first <- pd
		d_first$y[first] <- val
		d_later <- pd
		d_later$y[later] <- val
		for (f in list(fetwfe, etwfe, betwfe, twfeCovs)) {
			expect_error(
				fit(f, d_first),
				"response column 'y' must not contain infinite \\(Inf or -Inf\\) values"
			)
			expect_error(
				fit(f, d_later),
				"response column 'y' must not contain infinite \\(Inf or -Inf\\) values"
			)
		}
		for (f in list(fetwfe, betwfe)) {
			expect_error(
				fit(f, d_first, lambda_selection = "bic"),
				"response column 'y' must not contain infinite \\(Inf or -Inf\\) values"
			)
		}
	}

	d_all <- pd
	d_all$y <- Inf
	expect_error(
		fit(fetwfe, d_all),
		"response column 'y' must not contain infinite \\(Inf or -Inf\\) values"
	)
})

test_that("an infinite response in a dropped unit or period stops the fit (#602)", {
	d_unit <- pd
	always_rows <- pd$unit == unique(pd$unit)[1]
	d_unit$treatment[always_rows] <- 1L
	d_unit$y[always_rows] <- Inf
	expect_error(
		fit(fetwfe, d_unit),
		"response column 'y' must not contain infinite"
	)

	# Without never-treated units, the last periods are dropped.
	d_period <- pd[pd$unit %in% pd$unit[pd$treatment == 1], ]
	d_period$y[d_period$time == max(pd$time)] <- Inf
	expect_error(
		fit(fetwfe, d_period),
		"response column 'y' must not contain infinite"
	)
})

test_that("Inf and -Inf in a covariate's first period are rejected by name (#602)", {
	for (val in c(Inf, -Inf)) {
		d <- pd
		d$cov1[first] <- val
		for (f in list(fetwfe, etwfe, betwfe, twfeCovs)) {
			expect_error(
				fit(f, d),
				"covariate column\\(s\\) must not contain infinite \\(Inf or -Inf\\) values in the first time period: cov1"
			)
		}
	}

	d_both <- pd
	d_both$cov1[first] <- Inf
	d_both$cov2[first] <- -Inf
	expect_error(
		fit(fetwfe, d_both, covs = c("cov1", "cov2")),
		"first time period: cov1, cov2"
	)

	d_one <- pd
	d_one$cov2[first] <- Inf
	expect_error(
		fit(fetwfe, d_one, covs = c("cov1", "cov2")),
		"first time period: cov2$"
	)
})

test_that("an infinite value in a covariate that is dropped anyway is ignored (#602)", {
	d_na <- pd
	d_na$cov1[first] <- -Inf
	d_na$cov1[pd$unit == unique(pd$unit)[3] & pd$time == min(pd$time)] <- NA
	expect_warning(
		res_na <- fit(fetwfe, d_na, covs = c("cov1", "cov2")),
		"removed because they contained missing values"
	)
	expect_identical(res_na$d, 1L)

	d_const <- pd
	d_const$cov1[pd$time == min(pd$time)] <- Inf
	expect_warning(
		res_const <- fit(fetwfe, d_const, covs = c("cov1", "cov2")),
		"removed because all units had the same first-period value"
	)
	expect_identical(res_const$d, 1L)
})

test_that("NaN and later-period or dropped-unit Inf in covariates keep existing behavior (#602)", {
	d_nan <- pd
	d_nan$cov1[first] <- NaN
	expect_warning(
		res_nan <- fit(fetwfe, d_nan),
		"All covariates were removed due to missing values in the first period"
	)
	expect_identical(res_nan$d, 0L)

	res_base <- fit(fetwfe, pd)
	d_later <- pd
	d_later$cov1[later] <- Inf
	expect_no_warning(res_later <- fit(fetwfe, d_later))
	expect_identical(res_later$att_hat, res_base$att_hat)

	d_dropped <- pd
	always_unit <- unique(pd$unit)[1]
	always_rows <- d_dropped$unit == always_unit
	d_dropped$treatment[always_rows] <- 1L
	d_dropped$cov1[always_rows & d_dropped$time == min(pd$time)] <- Inf
	expect_warning(
		res_dropped <- fit(fetwfe, d_dropped),
		"treated in the first time period"
	)
	expect_identical(res_dropped$d, 1L)

	d_fac <- pd
	d_fac$grp <- factor(ifelse(seq_len(nrow(pd)) %% 2L == 0L, "Inf", "ok"))
	res_fac <- fit(fetwfe, d_fac, covs = c("cov1", "grp"))
	expect_identical(res_fac$d, 2L)
})
