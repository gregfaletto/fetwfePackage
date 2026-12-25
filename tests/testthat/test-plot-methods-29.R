library(testthat)
library(fetwfe)

# plot() methods for fetwfe, fetwfe_etwfe, betwfe, and simultaneous_cis
# (ggplot output, selection encoding, missing-SE, and 1-2 row event studies).

.plot_setup <- function() {
	set.seed(2026)
	coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
	# Continue the ambient RNG set above.
	simulateData(coefs, N = 60, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = NA)
}

.plot_fit_cache <- new.env(parent = emptyenv())
.plot_fit <- function(est) {
	if (!exists(est, envir = .plot_fit_cache, inherits = FALSE)) {
		sim <- .plot_setup()
		fit <- switch(
			est,
			fetwfe = fetwfeWithSimulatedData(sim, lambda_selection = "bic"),
			etwfe = etwfeWithSimulatedData(sim),
			betwfe = betwfeWithSimulatedData(sim, lambda_selection = "bic")
		)
		assign(est, fit, envir = .plot_fit_cache)
	}
	get(est, envir = .plot_fit_cache, inherits = FALSE)
}

test_that("plot.fetwfe / .fetwfe_etwfe / .betwfe return ggplot objects (both types)", {
	skip_if_not_installed("ggplot2")
	cases <- list(
		fetwfe = .plot_fit("fetwfe"),
		etwfe = .plot_fit("etwfe"),
		betwfe = .plot_fit("betwfe")
	)
	for (cls in names(cases)) {
		for (ty in c("catt", "event_study")) {
			p <- plot(cases[[cls]], type = ty)
			expect_s3_class(p, "ggplot")
		}
	}
})

test_that("default type is 'event_study'", {
	skip_if_not_installed("ggplot2")
	res <- .plot_fit("fetwfe")
	p_default <- plot(res)
	p_event <- plot(res, type = "event_study")
	expect_equal(nrow(p_default$data), nrow(p_event$data))
	expect_equal(nrow(p_default$data), nrow(eventStudy(res)))
})

test_that("conf_int = FALSE drops the error-bar layer", {
	skip_if_not_installed("ggplot2")
	res <- .plot_fit("fetwfe")
	for (ty in c("event_study", "catt")) {
		p_with <- plot(res, type = ty)
		p_without <- plot(res, type = ty, conf_int = FALSE)
		geom_names_with <- vapply(
			p_with$layers,
			function(l) class(l$geom)[1L],
			character(1L)
		)
		geom_names_without <- vapply(
			p_without$layers,
			function(l) class(l$geom)[1L],
			character(1L)
		)
		expect_true("GeomErrorbar" %in% geom_names_with, info = ty)
		expect_false("GeomErrorbar" %in% geom_names_without, info = ty)
		expect_identical(
			geom_names_without,
			geom_names_with[geom_names_with != "GeomErrorbar"],
			info = ty
		)
	}
})

test_that("selection encoding appears only for fetwfe / betwfe", {
	skip_if_not_installed("ggplot2")
	# Match scale name ("Selected"); ggplot2 normalizes the color aesthetic name.
	has_selected_scale <- function(p) {
		any(vapply(
			p$scales$scales,
			function(s) identical(s$name, "Selected"),
			logical(1L)
		))
	}
	# Use type = "catt"; event_study has no selection encoding.
	expect_true(
		has_selected_scale(plot(.plot_fit("fetwfe"), type = "catt"))
	)
	expect_true(
		has_selected_scale(plot(.plot_fit("betwfe"), type = "catt"))
	)
	expect_false(
		has_selected_scale(plot(.plot_fit("etwfe"), type = "catt"))
	)
})

test_that("invalid `type` is rejected", {
	skip_if_not_installed("ggplot2")
	res <- .plot_fit("fetwfe")
	expect_error(plot(res, type = "wrong"), "should be one of")
})

test_that("plot() stops with its method's message when ggplot2 is missing", {
	fits <- list(
		fetwfe = .plot_fit("fetwfe"),
		fetwfe_etwfe = .plot_fit("etwfe"),
		betwfe = .plot_fit("betwfe")
	)
	sci <- simultaneousCIs(fits$fetwfe)
	msg_est <- paste0(
		"plot() for fetwfe / etwfe / betwfe results requires the ",
		"`ggplot2` package. Install it with ",
		"`install.packages(\"ggplot2\")`."
	)
	msg_sci <- paste0(
		"plot.simultaneous_cis requires ggplot2. Install via ",
		"install.packages('ggplot2')."
	)
	rn <- base::requireNamespace
	testthat::with_mocked_bindings(
		{
			for (nm in names(fits)) {
				for (ty in c("event_study", "catt")) {
					expect_identical(
						tryCatch(
							{
								plot(fits[[nm]], type = ty)
								"no error"
							},
							error = conditionMessage
						),
						msg_est,
						info = paste(nm, ty)
					)
				}
			}
			expect_identical(
				tryCatch(
					{
						plot(sci)
						"no error"
					},
					error = conditionMessage
				),
				msg_sci
			)
		},
		requireNamespace = function(package, ...) {
			if (identical(package, "ggplot2")) FALSE else rn(package, ...)
		},
		.package = "base"
	)
})

# Call fetwfe() directly for gls = FALSE so simulator variances are not passed.
.no_se_fit_505_cache <- new.env(parent = emptyenv())
.no_se_fit_505 <- function(name) {
	if (!exists(name, envir = .no_se_fit_505_cache, inherits = FALSE)) {
		cf <- genCoefs(
			G = 3,
			T = 4,
			d = 2,
			density = 0.5,
			eff_size = 2,
			seed = 123
		)
		sim <- simulateData(
			cf,
			N = 120,
			sig_eps_sq = 0.5,
			sig_eps_c_sq = 0.5,
			seed = 456
		)
		fit <- switch(
			name,
			fetwfe_q1 = fetwfeWithSimulatedData(
				sim,
				q = 1,
				lambda_selection = "bic"
			),
			betwfe_q1 = betwfeWithSimulatedData(
				sim,
				q = 1,
				lambda_selection = "bic"
			),
			fetwfe_gls_false = fetwfe(
				pdata = sim$pdata,
				time_var = sim$time_var,
				unit_var = sim$unit_var,
				treatment = sim$treatment,
				response = sim$response,
				covs = sim$covs,
				gls = FALSE,
				lambda_selection = "bic"
			),
			stop("unknown fixture: ", name)
		)
		assign(name, fit, envir = .no_se_fit_505_cache)
	}
	get(name, envir = .no_se_fit_505_cache, inherits = FALSE)
}

test_that("a fit without standard errors stores numeric NA", {
	for (nm in c("fetwfe_q1", "betwfe_q1", "fetwfe_gls_false")) {
		fit <- .no_se_fit_505(nm)
		na_g <- rep(NA_real_, nrow(fit$catt_df))
		expect_true(inherits(fit, sub("_.*", "", nm)), info = nm)
		expect_false(fit$calc_ses, info = nm)
		cs <- cohortStudy(fit)
		for (col in c("se", "ci_low", "ci_high")) {
			expect_identical(
				fit$catt_df[[col]],
				na_g,
				info = paste(nm, "catt_df", col)
			)
			expect_identical(
				cs[[col]],
				na_g,
				info = paste(nm, "cohortStudy", col)
			)
		}
		expect_identical(
			generics::tidy(fit)$std.error,
			c(NA_real_, na_g),
			info = paste(nm, "tidy std.error")
		)
	}
})

test_that("the catt plot of a fit without standard errors builds", {
	skip_if_not_installed("ggplot2")
	for (nm in c("fetwfe_q1", "betwfe_q1", "fetwfe_gls_false")) {
		fit <- .no_se_fit_505(nm)
		expect_false(fit$calc_ses, info = nm)
		p <- plot(fit, type = "catt")
		expect_error(
			ggplot2::ggplot_build(p),
			NA,
			info = paste(nm, "catt, default alpha")
		)
		p <- plot(fit, type = "catt", alpha = 0.1)
		expect_error(
			ggplot2::ggplot_build(p),
			NA,
			info = paste(nm, "catt, alpha = 0.1")
		)
	}
})

test_that("a fit saved before #505 (logical interval columns) still plots", {
	skip_if_not_installed("ggplot2")
	fit <- .no_se_fit_505("fetwfe_q1")
	n <- nrow(fit$catt_df)
	for (col in c("se", "ci_low", "ci_high")) {
		fit$catt_df[[col]] <- rep(NA, n)
		expect_true(is.logical(fit$catt_df[[col]]), info = col)
	}
	na_g <- rep(NA_real_, n)
	p <- plot(fit, type = "catt")
	expect_identical(p$data$ci_low, na_g)
	expect_identical(p$data$ci_high, na_g)
	expect_error(ggplot2::ggplot_build(p), NA)
})

test_that("the catt plot converts only logical bounds", {
	skip_if_not_installed("ggplot2")
	fit <- .no_se_fit_505("fetwfe_q1")
	bad <- factor(seq_len(nrow(fit$catt_df)) / 10)
	for (col in c("ci_low", "ci_high")) {
		fit$catt_df[[col]] <- bad
	}
	p <- plot(fit, type = "catt")
	expect_identical(p$data$ci_low, bad)
	expect_identical(p$data$ci_high, bad)
})

test_that("on a fit with standard errors the catt plot draws the fit's own bounds", {
	skip_if_not_installed("ggplot2")
	fit <- .plot_fit("fetwfe")
	expect_true(fit$calc_ses)
	p <- plot(fit, type = "catt")
	for (b in c("ci_low", "ci_high")) {
		x <- fit$catt_df[[b]]
		expect_true(is.double(x) && all(is.finite(x)), info = b)
		expect_identical(p$data[[b]], x, info = b)
	}
})

# One cohort adopting in period adopt of 5 reaches event times 0..(5 - adopt).
.one_cohort_fit_515 <- function(adopt) {
	set.seed(515)
	pd <- expand.grid(
		year = 1:5,
		unit = paste0("u", 1:60),
		stringsAsFactors = FALSE
	)
	pd$treated <- as.integer(pd$unit %in% paste0("u", 1:30) & pd$year >= adopt)
	pd$y <- stats::rnorm(nrow(pd)) + 0.5 * pd$treated
	etwfe(
		pdata = pd,
		time_var = "year",
		unit_var = "unit",
		treatment = "treated",
		response = "y",
		verbose = FALSE
	)
}

.geom_names_515 <- function(fit) {
	vapply(plot(fit)$layers, function(l) class(l$geom)[1L], character(1L))
}

test_that("plot() draws a one-row event study's point without a line", {
	skip_if_not_installed("ggplot2")
	skip_if_not_installed("lme4")
	fit <- .one_cohort_fit_515(5L)
	expect_identical(nrow(eventStudy(fit)), 1L)
	geom_names <- .geom_names_515(fit)
	expect_true("GeomPoint" %in% geom_names)
	expect_false("GeomLine" %in% geom_names)
})

test_that("plot() joins a two-row event study's points with a line", {
	skip_if_not_installed("ggplot2")
	skip_if_not_installed("lme4")
	fit <- .one_cohort_fit_515(4L)
	expect_identical(nrow(eventStudy(fit)), 2L)
	expect_true("GeomLine" %in% .geom_names_515(fit))
})

test_that("plot() rejects a conf_int that is not TRUE or FALSE (#669)", {
	res <- .plot_fit("etwfe")
	for (bad in list(1, "yes", NA, c(TRUE, FALSE), NULL)) {
		for (ty in c("catt", "event_study")) {
			expect_error(
				plot(res, type = ty, conf_int = bad),
				"`conf_int` must be a single logical"
			)
		}
	}
})
