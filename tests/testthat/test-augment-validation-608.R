# Validation, tibble coercion, and balanced-panel alignment for augment() (#608).

.aug608_cache <- new.env(parent = emptyenv())

.aug608_fixture <- function() {
	if (!exists("fx", envir = .aug608_cache, inherits = FALSE)) {
		coefs <- genCoefs(
			G = 2,
			T = 4,
			d = 1,
			density = 0.5,
			eff_size = 2,
			seed = 608
		)
		sim <- simulateData(
			coefs,
			N = 25,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			guarantee_rank_condition = TRUE,
			seed = 608
		)
		pdata_p1 <- sim$pdata
		never_treated <- unique(
			pdata_p1$unit[
				vapply(
					unique(pdata_p1$unit),
					function(u) {
						all(pdata_p1$treatment[pdata_p1$unit == u] == 0L)
					},
					logical(1)
				)
			]
		)
		u_first <- never_treated[1L]
		pdata_p1$treatment[pdata_p1$unit == u_first] <- 1L
		pdata_pre <- pdata_p1[pdata_p1$unit != u_first, , drop = FALSE]

		common_args <- list(
			pdata = pdata_p1,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = "cov1",
			response = "y",
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			verbose = FALSE
		)

		fits <- list(
			fetwfe = suppressWarnings(do.call(fetwfe, common_args)),
			etwfe = suppressWarnings(do.call(etwfe, common_args)),
			betwfe = suppressWarnings(do.call(betwfe, common_args))
		)
		tw <- suppressWarnings(do.call(twfeCovs, common_args))

		assign(
			"fx",
			list(
				pdata_p1 = pdata_p1,
				pdata_pre = pdata_pre,
				u_first = u_first,
				fits = fits,
				tw = tw
			),
			envir = .aug608_cache
		)
	}
	get("fx", envir = .aug608_cache, inherits = FALSE)
}

test_that("augment() accepts tibble on auto-trim and no-trim paths across estimators", {
	skip_if_not_installed("tibble")
	fx <- .aug608_fixture()

	pdata_p1 <- fx$pdata_p1
	pdata_p1$region <- paste0("r_", pdata_p1$unit)
	pdata_pre <- fx$pdata_pre
	pdata_pre$region <- paste0("r_", pdata_pre$unit)

	tbl_p1 <- tibble::as_tibble(pdata_p1)
	tbl_pre <- tibble::as_tibble(pdata_pre)

	for (nm in names(fx$fits)) {
		fit <- fx$fits[[nm]]

		expect_warning(
			aug_df_p1 <- generics::augment(fit, data = pdata_p1),
			"treated in the first time period",
			fixed = TRUE
		)
		expect_warning(
			aug_tbl_p1 <- generics::augment(fit, data = tbl_p1),
			"treated in the first time period",
			fixed = TRUE
		)
		expect_identical(class(aug_tbl_p1), "data.frame")
		expect_false(fx$u_first %in% aug_tbl_p1$unit)
		expect_true(all(c("treatment", "region") %in% names(aug_tbl_p1)))
		expect_identical(aug_tbl_p1$unit, aug_df_p1$unit)
		expect_identical(aug_tbl_p1$time, aug_df_p1$time)
		expect_identical(aug_tbl_p1$region, aug_df_p1$region)
		expect_equal(aug_tbl_p1$.fitted, aug_df_p1$.fitted)
		expect_equal(aug_tbl_p1$.resid, aug_df_p1$.resid)

		expect_no_warning(
			aug_df_pre <- generics::augment(fit, data = pdata_pre)
		)
		expect_no_warning(
			aug_tbl_pre <- generics::augment(fit, data = tbl_pre)
		)
		expect_identical(class(aug_tbl_pre), "data.frame")
		expect_true(all(c("treatment", "region") %in% names(aug_tbl_pre)))
		expect_identical(aug_tbl_pre$unit, aug_df_pre$unit)
		expect_identical(aug_tbl_pre$time, aug_df_pre$time)
		expect_identical(aug_tbl_pre$region, aug_df_pre$region)
		expect_equal(aug_tbl_pre$.fitted, aug_df_pre$.fitted)
		expect_equal(aug_tbl_pre$.resid, aug_df_pre$.resid)
	}
})

test_that("augment() row order is invariant to shuffling tibble rows on both paths", {
	skip_if_not_installed("tibble")
	fx <- .aug608_fixture()

	set.seed(6081)
	shuf_p1 <- sample.int(nrow(fx$pdata_p1))
	shuf_pre <- sample.int(nrow(fx$pdata_pre))

	tbl_p1_shuf <- tibble::as_tibble(fx$pdata_p1[shuf_p1, , drop = FALSE])
	tbl_pre_shuf <- tibble::as_tibble(fx$pdata_pre[shuf_pre, , drop = FALSE])

	for (nm in names(fx$fits)) {
		fit <- fx$fits[[nm]]

		expect_warning(
			aug_ref_p1 <- generics::augment(fit, data = fx$pdata_p1),
			"treated in the first time period",
			fixed = TRUE
		)
		expect_warning(
			aug_shuf_p1 <- generics::augment(fit, data = tbl_p1_shuf),
			"treated in the first time period",
			fixed = TRUE
		)
		expect_identical(class(aug_shuf_p1), "data.frame")
		expect_identical(aug_shuf_p1$unit, aug_ref_p1$unit)
		expect_identical(aug_shuf_p1$time, aug_ref_p1$time)
		expect_equal(aug_shuf_p1$.fitted, aug_ref_p1$.fitted)
		expect_equal(aug_shuf_p1$.resid, aug_ref_p1$.resid)

		expect_no_warning(
			aug_ref_pre <- generics::augment(fit, data = fx$pdata_pre)
		)
		expect_no_warning(
			aug_shuf_pre <- generics::augment(fit, data = tbl_pre_shuf)
		)
		expect_identical(class(aug_shuf_pre), "data.frame")
		expect_identical(aug_shuf_pre$unit, aug_ref_pre$unit)
		expect_identical(aug_shuf_pre$time, aug_ref_pre$time)
		expect_equal(aug_shuf_pre$.fitted, aug_ref_pre$.fitted)
		expect_equal(aug_shuf_pre$.resid, aug_ref_pre$.resid)
	}
})

test_that("augment() rejects non-data.frame inputs with an augment() error", {
	fx <- .aug608_fixture()
	bad_inputs <- list(
		NULL,
		list(unit = "1", time = 1L, y = 0),
		matrix(1:4, nrow = 2L),
		1:5
	)

	for (nm in names(fx$fits)) {
		fit <- fx$fits[[nm]]
		for (bad in bad_inputs) {
			expect_error(
				generics::augment(fit, data = bad),
				"augment(): `data` must be a data.frame.",
				fixed = TRUE
			)
		}
	}
})

test_that("augment() rejects missing unit_var and time_var on both paths", {
	fx <- .aug608_fixture()
	fit <- fx$fits$fetwfe

	for (base_df in list(fx$pdata_pre, fx$pdata_p1)) {
		d_no_unit <- base_df
		d_no_unit$unit <- NULL
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_no_unit),
				"augment(): the unit column 'unit' (from `x$unit_var`) is not in `data`.",
				fixed = TRUE
			)
		)

		d_no_time <- base_df
		d_no_time$time <- NULL
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_no_time),
				"augment(): the time column 'time' (from `x$time_var`) is not in `data`.",
				fixed = TRUE
			)
		)
	}
})

test_that("augment() accepts non-tibble data.frame subclasses and returns plain data.frame", {
	fx <- .aug608_fixture()
	sub_p1 <- structure(
		fx$pdata_p1,
		class = c("custom_panel", "data.frame")
	)
	sub_pre <- structure(
		fx$pdata_pre,
		class = c("custom_panel", "data.frame")
	)

	for (nm in names(fx$fits)) {
		fit <- fx$fits[[nm]]
		ref <- generics::augment(fit, data = fx$pdata_pre)

		expect_warning(
			aug_p1 <- generics::augment(fit, data = sub_p1),
			"treated in the first time period",
			fixed = TRUE
		)
		expect_identical(class(aug_p1), "data.frame")
		expect_identical(aug_p1$unit, ref$unit)
		expect_identical(aug_p1$time, ref$time)
		expect_equal(aug_p1$.fitted, ref$.fitted, tolerance = 1e-10)
		expect_equal(aug_p1$.resid, ref$.resid, tolerance = 1e-10)

		aug_pre <- generics::augment(fit, data = sub_pre)
		expect_identical(class(aug_pre), "data.frame")
		expect_identical(aug_pre$unit, ref$unit)
		expect_identical(aug_pre$time, ref$time)
		expect_equal(aug_pre$.fitted, ref$.fitted, tolerance = 1e-10)
		expect_equal(aug_pre$.resid, ref$.resid, tolerance = 1e-10)
	}
})

test_that("augment() rejects wrong storage types and matrix columns for unit_var and time_var on both paths", {
	fx <- .aug608_fixture()
	fit <- fx$fits$fetwfe

	for (d0 in list(fx$pdata_pre, fx$pdata_p1)) {
		d_unit_fac <- d0
		d_unit_fac$unit <- factor(
			d0$unit,
			levels = rev(sort(unique(d0$unit)))
		)
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_unit_fac),
				"augment(): unit column 'unit' must be a character vector (matching fit-time storage type).",
				fixed = TRUE
			)
		)

		d_unit_int <- d0
		d_unit_int$unit <- as.integer(factor(d0$unit))
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_unit_int),
				"augment(): unit column 'unit' must be a character vector (matching fit-time storage type).",
				fixed = TRUE
			)
		)

		d_unit_mat <- d0
		d_unit_mat$unit <- I(cbind(d0$unit, d0$unit))
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_unit_mat),
				"augment(): unit column 'unit' must be a character vector (matching fit-time storage type).",
				fixed = TRUE
			)
		)

		d_time_chr <- d0
		d_time_chr$time <- as.character(d0$time)
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_time_chr),
				"augment(): time column 'time' must be an integer vector (matching fit-time storage type).",
				fixed = TRUE
			)
		)

		d_time_dbl <- d0
		d_time_dbl$time <- as.numeric(d0$time)
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_time_dbl),
				"augment(): time column 'time' must be an integer vector (matching fit-time storage type).",
				fixed = TRUE
			)
		)

		d_time_fac <- d0
		d_time_fac$time <- factor(d0$time)
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_time_fac),
				"augment(): time column 'time' must be an integer vector (matching fit-time storage type).",
				fixed = TRUE
			)
		)

		d_time_mat <- d0
		d_time_mat$time <- I(cbind(d0$time, d0$time))
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_time_mat),
				"augment(): time column 'time' must be an integer vector (matching fit-time storage type).",
				fixed = TRUE
			)
		)
	}
})

test_that("augment() rejects non-numeric and matrix response columns on both paths", {
	fx <- .aug608_fixture()
	fit <- fx$fits$fetwfe

	for (base_df in list(fx$pdata_pre, fx$pdata_p1)) {
		d_chr <- base_df
		d_chr$y <- as.character(base_df$y)
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_chr),
				"augment(): column 'y' must be numeric.",
				fixed = TRUE
			)
		)

		d_fac <- base_df
		d_fac$y <- factor(base_df$y)
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_fac),
				"augment(): column 'y' must be numeric.",
				fixed = TRUE
			)
		)

		d_mat <- base_df
		d_mat$y <- I(cbind(base_df$y, base_df$y))
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_mat),
				"augment(): column 'y' must be numeric.",
				fixed = TRUE
			)
		)
	}
})

test_that("augment() rejects NA values in unit_var and time_var", {
	fx <- .aug608_fixture()
	fit <- fx$fits$fetwfe

	for (base_df in list(fx$pdata_pre, fx$pdata_p1)) {
		d_na_unit <- base_df
		d_na_unit$unit[1L] <- NA_character_
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_na_unit),
				"augment(): unit column 'unit' must not contain missing values (NA).",
				fixed = TRUE
			)
		)

		d_na_time <- base_df
		d_na_time$time[1L] <- NA_integer_
		expect_no_warning(
			expect_error(
				generics::augment(fit, data = d_na_time),
				"augment(): time column 'time' must not contain missing values (NA).",
				fixed = TRUE
			)
		)
	}
})

test_that("augment() validates treatment on auto-trim path before idCohorts()", {
	fx <- .aug608_fixture()
	fit <- fx$fits$fetwfe
	d0 <- fx$pdata_p1

	d_missing <- d0
	d_missing$treatment <- NULL
	expect_no_warning(
		expect_error(
			generics::augment(fit, data = d_missing),
			"augment(): the treatment column 'treatment' (from `x$treatment`) is not in `data`",
			fixed = TRUE
		)
	)

	d_dbl <- d0
	d_dbl$treatment <- as.numeric(d0$treatment)
	expect_no_warning(
		expect_error(
			generics::augment(fit, data = d_dbl),
			"augment(): treatment column 'treatment' must be an integer vector with 0/1 values.",
			fixed = TRUE
		)
	)

	d_chr <- d0
	d_chr$treatment <- as.character(d0$treatment)
	expect_no_warning(
		expect_error(
			generics::augment(fit, data = d_chr),
			"augment(): treatment column 'treatment' must be an integer vector with 0/1 values.",
			fixed = TRUE
		)
	)

	d_mat <- d0
	d_mat$treatment <- I(cbind(d0$treatment, d0$treatment))
	expect_no_warning(
		expect_error(
			generics::augment(fit, data = d_mat),
			"augment(): treatment column 'treatment' must be an integer vector with 0/1 values.",
			fixed = TRUE
		)
	)

	d_na <- d0
	d_na$treatment[1L] <- NA_integer_
	expect_no_warning(
		expect_error(
			generics::augment(fit, data = d_na),
			"augment(): treatment column 'treatment' must contain only 0L and 1L values",
			fixed = TRUE
		)
	)

	d_two <- d0
	d_two$treatment[1L] <- 2L
	expect_no_warning(
		expect_error(
			generics::augment(fit, data = d_two),
			"augment(): treatment column 'treatment' must contain only 0L and 1L values",
			fixed = TRUE
		)
	)
})

test_that("augment() allows dropping treatment on pre-trimmed panel", {
	fx <- .aug608_fixture()
	d_no_treat <- fx$pdata_pre
	d_no_treat$treatment <- NULL

	for (nm in names(fx$fits)) {
		fit <- fx$fits[[nm]]
		aug_ref <- generics::augment(fit, data = fx$pdata_pre)
		expect_no_warning(
			aug_nt <- generics::augment(fit, data = d_no_treat)
		)
		expect_identical(class(aug_nt), "data.frame")
		expect_false("treatment" %in% names(aug_nt))
		expect_identical(aug_nt$unit, aug_ref$unit)
		expect_identical(aug_nt$time, aug_ref$time)
		expect_equal(aug_nt$.fitted, aug_ref$.fitted)
		expect_equal(aug_nt$.resid, aug_ref$.resid)
	}
})

test_that("augment() rejects unbalanced and duplicate-key same-nrow panels across estimators", {
	fx <- .aug608_fixture()
	d0 <- fx$pdata_pre
	u_vals <- sort(unique(d0$unit))
	t_vals <- sort(unique(d0$time))

	# 1. Duplicate (unit, time) pair with n_units == N and n_times == T.
	d_dup <- d0
	idx_b1 <- which(d_dup$unit == u_vals[2L] & d_dup$time == t_vals[1L])[1L]
	d_dup$unit[idx_b1] <- u_vals[1L]

	# 2. Split-unit panel: n_units == N + 1, n_times == T, no duplicate keys.
	d_split <- d0
	idx_split <- which(
		d_split$unit == u_vals[1L] & d_split$time %in% t_vals[3:4]
	)
	d_split$unit[idx_split] <- "unit_split_extra"

	# 3. Wrong (N, T) factor pair with equal N * T and no duplicate keys.
	n_half <- length(u_vals) / 2L
	d_factor <- d0
	d_factor$unit <- rep(
		sprintf("f_%02d", seq_len(n_half)),
		each = length(t_vals) * 2L
	)
	d_factor$time <- rep(seq_len(length(t_vals) * 2L), times = n_half)

	# 4. Extra time period: n_units == N, n_times == T + 1, no duplicate keys.
	d_extra_t <- d0
	idx_t <- which(
		d_extra_t$unit == u_vals[1L] &
			d_extra_t$time == t_vals[length(t_vals)]
	)[1L]
	d_extra_t$time[idx_t] <- max(t_vals) + 1L

	for (nm in names(fx$fits)) {
		fit <- fx$fits[[nm]]

		expect_error(
			generics::augment(fit, data = d_dup),
			paste0(
				"observed ",
				fit$N,
				" unique units, ",
				fit$T,
				" unique time periods, and duplicate (unit, time) rows."
			),
			fixed = TRUE
		)

		expect_error(
			generics::augment(fit, data = d_split),
			paste0(
				"observed ",
				fit$N + 1L,
				" unique units, ",
				fit$T,
				" unique time periods."
			),
			fixed = TRUE
		)

		expect_error(
			generics::augment(fit, data = d_factor),
			paste0(
				"observed ",
				as.integer(n_half),
				" unique units, ",
				fit$T * 2L,
				" unique time periods."
			),
			fixed = TRUE
		)

		expect_error(
			generics::augment(fit, data = d_extra_t),
			paste0(
				"observed ",
				fit$N,
				" unique units, ",
				fit$T + 1L,
				" unique time periods."
			),
			fixed = TRUE
		)
	}
})

test_that("augment() rejects collation-tie interleaved duplicate keys across estimators", {
	fx <- .aug608_fixture()
	d0 <- fx$pdata_pre
	u_vals <- sort(unique(d0$unit))
	t_vals <- sort(unique(d0$time))

	if (isTRUE(capabilities("ICU"))) {
		old_icu <- icuGetCollate(type = "valid")
		on.exit(
			{
				if (identical(old_icu, "ICU not in use")) {
					icuSetCollate(locale = "none")
				} else {
					icuSetCollate(locale = old_icu)
				}
			},
			add = TRUE
		)
		icuSetCollate(locale = "en_US")
	}

	d_coll <- d0
	d_coll$unit[d_coll$unit == u_vals[1L]] <- "e\u0301"
	d_coll$unit[d_coll$unit == u_vals[2L]] <- "\u00e9"
	idx_c1 <- which(d_coll$unit == u_vals[3L] & d_coll$time == t_vals[1L])[1L]
	d_coll$unit[idx_c1] <- "e\u0301"
	idx_nfd <- which(d_coll$unit == "e\u0301" & d_coll$time == t_vals[1L])
	idx_nfc <- which(d_coll$unit == "\u00e9" & d_coll$time == t_vals[1L])
	rest <- setdiff(seq_len(nrow(d_coll)), c(idx_nfd, idx_nfc))
	d_coll <- d_coll[
		c(idx_nfd[1L], idx_nfc[1L], idx_nfd[2L], rest),
		,
		drop = FALSE
	]

	for (nm in names(fx$fits)) {
		fit <- fx$fits[[nm]]
		expect_error(
			generics::augment(fit, data = d_coll),
			paste0(
				"observed ",
				fit$N,
				" unique units, ",
				fit$T,
				" unique time periods, and duplicate (unit, time) rows."
			),
			fixed = TRUE
		)
	}
})

test_that("augment() rejects mixed UTF-8 and Latin-1 duplicate keys across estimators", {
	fx <- .aug608_fixture()
	d0 <- fx$pdata_pre
	u_vals <- sort(unique(d0$unit))
	t_vals <- sort(unique(d0$time))

	u_utf8 <- enc2utf8("\u00e9")
	u_mid <- enc2utf8("\u0100")
	u_lat1 <- "\xe9"
	Encoding(u_lat1) <- "latin1"

	d_enc <- d0
	d_enc$unit[d_enc$unit == u_vals[1L]] <- u_utf8
	d_enc$unit[d_enc$unit == u_vals[2L]] <- u_mid
	idx_c1 <- which(d_enc$unit == u_vals[3L] & d_enc$time == t_vals[1L])[1L]
	d_enc$unit[idx_c1] <- u_lat1

	for (nm in names(fx$fits)) {
		fit <- fx$fits[[nm]]
		expect_error(
			generics::augment(fit, data = d_enc),
			paste0(
				"observed ",
				fit$N,
				" unique units, ",
				fit$T,
				" unique time periods, and duplicate (unit, time) rows."
			),
			fixed = TRUE
		)
	}
})

test_that("augment() interpolates custom unit_var and time_var names in duplicate-key error", {
	fx <- .aug608_fixture()
	d_custom <- fx$pdata_pre
	names(d_custom)[names(d_custom) == "unit"] <- "state_id"
	names(d_custom)[names(d_custom) == "time"] <- "year_num"

	fit_custom <- fetwfe(
		pdata = d_custom,
		time_var = "year_num",
		unit_var = "state_id",
		treatment = "treatment",
		covs = "cov1",
		response = "y",
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		verbose = FALSE
	)

	u_vals <- sort(unique(d_custom$state_id))
	t_vals <- sort(unique(d_custom$year_num))
	d_dup <- d_custom
	idx_b1 <- which(
		d_dup$state_id == u_vals[2L] & d_dup$year_num == t_vals[1L]
	)[1L]
	d_dup$state_id[idx_b1] <- u_vals[1L]

	expect_error(
		generics::augment(fit_custom, data = d_dup),
		paste0(
			"augment(): `data` must form a balanced ",
			fit_custom$N,
			" x ",
			fit_custom$T,
			" panel with unique (state_id, year_num) rows; observed ",
			fit_custom$N,
			" unique units, ",
			fit_custom$T,
			" unique time periods, and duplicate (state_id, year_num) rows."
		),
		fixed = TRUE
	)
})

test_that("augment() rejects too-few-rows inputs before idCohorts()", {
	fx <- .aug608_fixture()
	fit <- fx$fits$fetwfe
	n_design <- nrow(fit$internal$X_ints)

	d_zero <- fx$pdata_pre[0L, , drop = FALSE]
	expect_no_warning(
		expect_error(
			generics::augment(fit, data = d_zero),
			paste0(
				"augment(): `data` has 0 rows, fewer than the ",
				n_design,
				" rows in the fitted design."
			),
			fixed = TRUE
		)
	)

	d_short <- fx$pdata_pre[seq_len(10L), , drop = FALSE]
	expect_no_warning(
		expect_error(
			generics::augment(fit, data = d_short),
			paste0(
				"augment(): `data` has 10 rows, fewer than the ",
				n_design,
				" rows in the fitted design."
			),
			fixed = TRUE
		)
	)
})

test_that("augment.twfeCovs() remains unaffected", {
	fx <- .aug608_fixture()
	expect_error(
		generics::augment(fx$tw, data = fx$pdata_pre),
		"not defined for twfeCovs",
		fixed = TRUE
	)
})
