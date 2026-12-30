# Response-scale equivariance: scaling y by k > 0 (and supplied variances by k^2)
# scales estimates/SEs/bounds/coefs by k, lambdas by k^(2 - q), and variances by
# k^2, leaving model sizes, critical values, and p-values unchanged. Direct
# estimator calls (not *WithSimulatedData()) keep REML in the pipeline; gls = FALSE
# is the exception (unstandardized lambda grid, #490).

skip_on_cran()

.RSE428_TOL <- 1e-6
.RSE428_SCALES <- c(1e-9, 1e-6, 1e-3, 1e3, 1e6)

.rse428_sim <- simulateData(
	genCoefs(G = 3, T = 4, d = 2, density = 0.5, eff_size = 2, seed = 123),
	N = 120,
	sig_eps_sq = 0.5,
	sig_eps_c_sq = 0.5,
	seed = 456
)

# Warnings are left unsuppressed so unexpected extreme-scale warnings surface.
.rse428_scaled_fit <- function(estimator, k, ..., sim = .rse428_sim) {
	pdata <- sim$pdata
	pdata[[sim$response]] <- pdata[[sim$response]] * k
	estimator(
		pdata = pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		...
	)
}

.rse428_fits <- function(make, scales) {
	ks <- c(1, scales)
	fits <- stats::setNames(lapply(ks, make), as.character(ks))
	function(k) {
		key <- as.character(k)
		if (!key %in% names(fits)) {
			stop("no fit at k = ", key)
		}
		fits[[key]]
	}
}

# Lazy cache for default and pointwise fetwfe() fits shared across tests.
.rse428_cache <- new.env(parent = emptyenv())
.rse428_shared <- function(config, k) {
	id <- paste0(config, "@", as.character(k))
	if (!exists(id, envir = .rse428_cache, inherits = FALSE)) {
		fit <- switch(
			config,
			default = .rse428_scaled_fit(fetwfe, k),
			pointwise = .rse428_scaled_fit(fetwfe, k, ci_type = "pointwise"),
			stop("unknown configuration: ", config)
		)
		assign(id, fit, envir = .rse428_cache)
	}
	get(id, envir = .rse428_cache, inherits = FALSE)
}

.rse428_q <- function(power, get) {
	list(power = power, get = get)
}

.rse428_expect_equivariant <- function(
	at,
	quantities,
	scales,
	tolerance = .RSE428_TOL
) {
	ref <- at(1)
	for (k in scales) {
		obj <- at(k)
		for (nm in names(quantities)) {
			spec <- quantities[[nm]]
			expect_equal(
				spec$get(obj) / k^spec$power,
				spec$get(ref),
				tolerance = tolerance,
				info = sprintf("%s at k = %g", nm, k)
			)
		}
	}
}

# bounds is for ci_type = "pointwise" fits; variances = FALSE when both supplied.
.rse428_fit_quantities <- function(
	q = 0.5,
	penalized = TRUE,
	ses = TRUE,
	bounds = TRUE,
	variances = TRUE
) {
	out <- list(
		att_hat = .rse428_q(1, function(f) f$att_hat),
		beta_hat = .rse428_q(1, function(f) f$beta_hat),
		catt_hats = .rse428_q(1, function(f) f$catt_hats)
	)
	if (variances) {
		out$sig_eps_sq <- .rse428_q(2, function(f) f$sig_eps_sq)
		out$sig_eps_c_sq <- .rse428_q(2, function(f) f$sig_eps_c_sq)
	}
	if (ses) {
		out$att_se <- .rse428_q(1, function(f) f$att_se)
		out$catt_ses <- .rse428_q(1, function(f) f$catt_ses)
	}
	if (bounds) {
		out$ci_low <- .rse428_q(1, function(f) f$catt_df$ci_low)
		out$ci_high <- .rse428_q(1, function(f) f$catt_df$ci_high)
	}
	if (penalized) {
		out$lambda_star <- .rse428_q(2 - q, function(f) f$lambda_star)
		out$lambda.max <- .rse428_q(2 - q, function(f) f$lambda.max)
		out$lambda.min <- .rse428_q(2 - q, function(f) f$lambda.min)
		out$lambda_star_model_size <- .rse428_q(
			0,
			function(f) f$lambda_star_model_size
		)
	}
	out
}

.rse428_band_quantities <- list(
	ci_low = .rse428_q(1, function(f) f$catt_df$ci_low),
	ci_high = .rse428_q(1, function(f) f$catt_df$ci_high),
	p_value = .rse428_q(0, function(f) f$catt_df$p_value)
)

.rse428_sci_quantities <- list(
	estimate = .rse428_q(1, function(x) x$ci$estimate),
	pointwise_ci_low = .rse428_q(1, function(x) x$ci$pointwise_ci_low),
	pointwise_ci_high = .rse428_q(1, function(x) x$ci$pointwise_ci_high),
	simultaneous_ci_low = .rse428_q(1, function(x) x$ci$simultaneous_ci_low),
	simultaneous_ci_high = .rse428_q(1, function(x) x$ci$simultaneous_ci_high),
	critical_value = .rse428_q(0, function(x) x$critical_value),
	adjusted_p_values = .rse428_q(0, function(x) x$adjusted_p_values)
)

# Ensure k = 1 reference is non-degenerate (null fits are trivially equivariant).
.rse428_expect_live <- function(ref, penalized = TRUE) {
	if (penalized) {
		expect_gt(ref$lambda_star_model_size, 0L)
	}
	expect_true(any(ref$catt_hats != 0))
}

.rse428_expect_band_live <- function(p) {
	expect_gt(
		sum(is.finite(p)),
		1L,
		label = "finite adjusted p-values at k = 1"
	)
}

.rse428_expect_nuisance_live <- function(ref) {
	X <- ref$internal$X_final
	y <- as.numeric(ref$internal$y_final)[seq_len(ref$N * ref$T)]
	expect_true(any(fetwfe:::.fit_q1_nuisance(X, y, ref$N, ref$T)[-1] != 0))
}

.rse428_expect_route <- function(pw, df) {
	.rse428_expect_live(pw(1))
	.rse428_expect_equivariant(pw, .rse428_fit_quantities(), .RSE428_SCALES)
	.rse428_expect_live(df(1))
	.rse428_expect_band_live(df(1)$catt_df$p_value)
	.rse428_expect_equivariant(df, .rse428_band_quantities, .RSE428_SCALES)
}

test_that("fetwfe() on the default route (CV, q = 0.5) is equivariant (#428)", {
	skip_if_not_installed("lme4")
	.rse428_expect_route(
		pw = .rse428_fits(
			function(k) .rse428_shared("pointwise", k),
			.RSE428_SCALES
		),
		df = .rse428_fits(
			function(k) .rse428_shared("default", k),
			.RSE428_SCALES
		)
	)
})

test_that("fetwfe() with lambda_selection = \"bic\" is equivariant (#428)", {
	skip_if_not_installed("lme4")
	.rse428_expect_route(
		pw = .rse428_fits(
			function(k) {
				.rse428_scaled_fit(
					fetwfe,
					k,
					lambda_selection = "bic",
					ci_type = "pointwise"
				)
			},
			.RSE428_SCALES
		),
		df = .rse428_fits(
			function(k) .rse428_scaled_fit(fetwfe, k, lambda_selection = "bic"),
			.RSE428_SCALES
		)
	)
})

test_that("betwfe() is equivariant on both selection routes (#428)", {
	skip_if_not_installed("lme4")
	for (route in c("cv", "bic")) {
		.rse428_expect_route(
			pw = .rse428_fits(
				function(k) {
					.rse428_scaled_fit(
						betwfe,
						k,
						lambda_selection = route,
						ci_type = "pointwise"
					)
				},
				.RSE428_SCALES
			),
			df = .rse428_fits(
				function(k) {
					.rse428_scaled_fit(betwfe, k, lambda_selection = route)
				},
				.RSE428_SCALES
			)
		)
	}
})

.rse428_ridge_rows <- list(
	fetwfe = list(estimator = fetwfe, penalized = TRUE),
	betwfe = list(estimator = betwfe, penalized = TRUE),
	etwfe = list(estimator = etwfe, penalized = FALSE),
	twfeCovs = list(estimator = twfeCovs, penalized = FALSE)
)
for (.rse428_row in names(.rse428_ridge_rows)) {
	test_that(
		sprintf("%s(add_ridge = TRUE) is equivariant (#428)", .rse428_row),
		{
			skip_if_not_installed("lme4")
			row <- .rse428_ridge_rows[[.rse428_row]]
			at <- .rse428_fits(
				function(k) {
					.rse428_scaled_fit(
						row$estimator,
						k,
						add_ridge = TRUE,
						ci_type = "pointwise"
					)
				},
				.RSE428_SCALES
			)
			.rse428_expect_live(at(1), penalized = row$penalized)
			.rse428_expect_equivariant(
				at,
				.rse428_fit_quantities(penalized = row$penalized),
				.RSE428_SCALES
			)
		}
	)
}

test_that("fetwfe() with supplied variances rescaled with the response is equivariant (#428)", {
	at <- .rse428_fits(
		function(k) {
			.rse428_scaled_fit(
				fetwfe,
				k,
				sig_eps_sq = 0.5 * k^2,
				sig_eps_c_sq = 0.5 * k^2,
				ci_type = "pointwise"
			)
		},
		.RSE428_SCALES
	)
	.rse428_expect_live(at(1))
	.rse428_expect_equivariant(
		at,
		.rse428_fit_quantities(variances = FALSE),
		.RSE428_SCALES
	)
})

test_that("fetwfe(gls = FALSE) keeps the unstandardized grid: non-regression pin (#490)", {
	fit <- NULL
	expect_warning(
		fit <- .rse428_scaled_fit(fetwfe, 1, gls = FALSE, lambda.min = 1e-3),
		"Selected lambda_star equals the smallest penalty on the grid",
		fixed = TRUE
	)
	expect_equal(fit$att_hat, -1.402811267926442, tolerance = .RSE428_TOL)
	expect_equal(fit$lambda_star, 0.008563923612110618, tolerance = .RSE428_TOL)
	expect_identical(fit$lambda_star_model_size, 26L)
	expect_equal(
		fit$beta_hat,
		c(
			2.19415412993658,
			2.19415412993658,
			0,
			3.82570451866684,
			1.8950873274203,
			0,
			2.00369699053294,
			1.90672596237924,
			6.07501721509126,
			2.73585524074205,
			3.95597888338597,
			1.73696109702598,
			2.25297581980927,
			1.73696109702598,
			0,
			4.22169272792501,
			0,
			2.19744489615197,
			0,
			1.92564918320292,
			-1.69494598328747,
			0.21906726841447,
			2.03985533448977,
			-3.88926062099542,
			-2.2357998125828,
			-2.05140839935689,
			2.34871143128054,
			0.520360796631507,
			2.34871143128054,
			0.520360796631507,
			0.21733844010055,
			-0.536913040651817,
			4.27913227397223,
			0.520360796631507,
			3.89941559583443,
			0.520360796631507,
			5.95996344900284,
			0.520360796631507
		),
		tolerance = .RSE428_TOL
	)
})

# SEs and bounds are NA at q >= 1.
test_that("fetwfe(q = 1) is equivariant (#428)", {
	skip_if_not_installed("lme4")
	at <- .rse428_fits(
		function(k) .rse428_scaled_fit(fetwfe, k, q = 1),
		.RSE428_SCALES
	)
	.rse428_expect_live(at(1))
	.rse428_expect_equivariant(
		at,
		.rse428_fit_quantities(q = 1, ses = FALSE, bounds = FALSE),
		.RSE428_SCALES
	)
})

test_that("eventStudy(), cohortStudy() and cohortTimeATTs() are equivariant (#428)", {
	skip_if_not_installed("lme4")
	df <- function(k) .rse428_shared("default", k)
	pw <- function(k) .rse428_shared("pointwise", k)
	.rse428_expect_live(df(1))
	.rse428_expect_live(pw(1))
	es <- .rse428_fits(function(k) eventStudy(df(k)), .RSE428_SCALES)
	.rse428_expect_band_live(es(1)$p_value)
	.rse428_expect_equivariant(
		es,
		list(
			estimate = .rse428_q(1, function(x) x$estimate),
			se = .rse428_q(1, function(x) x$se),
			ci_low = .rse428_q(1, function(x) x$ci_low),
			ci_high = .rse428_q(1, function(x) x$ci_high),
			p_value = .rse428_q(0, function(x) x$p_value)
		),
		.RSE428_SCALES
	)
	.rse428_expect_equivariant(
		function(k) eventStudy(df(k), ci_type = "pointwise"),
		list(
			ci_low = .rse428_q(1, function(x) x$ci_low),
			ci_high = .rse428_q(1, function(x) x$ci_high)
		),
		.RSE428_SCALES
	)
	.rse428_expect_equivariant(
		function(k) cohortStudy(pw(k)),
		list(
			estimate = .rse428_q(1, function(x) x$estimate),
			se = .rse428_q(1, function(x) x$se),
			ci_low = .rse428_q(1, function(x) x$ci_low),
			ci_high = .rse428_q(1, function(x) x$ci_high)
		),
		.RSE428_SCALES
	)
	.rse428_expect_equivariant(
		function(k) cohortTimeATTs(df(k)),
		list(
			estimate = .rse428_q(1, function(x) x$estimate),
			se = .rse428_q(1, function(x) x$se)
		),
		.RSE428_SCALES
	)
})

.rse428_sci_methods <- list(
	analytic = function(k) {
		simultaneousCIs(.rse428_shared("default", k), method = "analytic")
	},
	bootstrap = function(k) {
		simultaneousCIs(
			.rse428_shared("default", k),
			method = "bootstrap",
			seed = 1
		)
	}
)

test_that("simultaneousCIs() is equivariant under both methods (#428)", {
	skip_if_not_installed("lme4")
	.rse428_expect_live(.rse428_shared("default", 1))
	for (band in .rse428_sci_methods) {
		at <- .rse428_fits(band, .RSE428_SCALES)
		.rse428_expect_band_live(at(1)$adjusted_p_values)
		.rse428_expect_equivariant(at, .rse428_sci_quantities, .RSE428_SCALES)
	}
})

test_that("simultaneousCIs() gives the same critical value and adjusted p-values at k = 1e-4 as at k = 1 (#489)", {
	skip_if_not_installed("lme4")
	for (band in .rse428_sci_methods) {
		at <- .rse428_fits(band, 1e-4)
		.rse428_expect_band_live(at(1)$adjusted_p_values)
		.rse428_expect_equivariant(
			at,
			.rse428_sci_quantities[c("critical_value", "adjusted_p_values")],
			1e-4
		)
	}
})

test_that("debiasedATT() is equivariant under both methods (#428)", {
	skip_if_not_installed("lme4")
	df <- function(k) .rse428_shared("default", k)
	.rse428_expect_live(df(1))
	.rse428_expect_equivariant(
		function(k) debiasedATT(df(k)),
		list(
			att = .rse428_q(1, function(x) x$att),
			se = .rse428_q(1, function(x) x$se),
			var_reg = .rse428_q(2, function(x) x$var_reg),
			var_weight = .rse428_q(2, function(x) x$var_weight)
		),
		.RSE428_SCALES
	)
	# Ensure k = 1 bootstrap critical value clears the qnorm(0.975) floor.
	expect_gt(
		debiasedATT(df(1), method = "bootstrap", seed = 17)$crit_value,
		stats::qnorm(0.975)
	)
	.rse428_expect_equivariant(
		function(k) debiasedATT(df(k), method = "bootstrap", seed = 17),
		list(
			att = .rse428_q(1, function(x) x$att),
			se = .rse428_q(1, function(x) x$se),
			ci_low = .rse428_q(1, function(x) x$ci_low),
			ci_high = .rse428_q(1, function(x) x$ci_high),
			crit_value = .rse428_q(0, function(x) x$crit_value)
		),
		.RSE428_SCALES
	)
})

test_that("debiasedATT()'s estimate on a fixed-p gls = FALSE fit is equivariant (#507)", {
	at <- .rse428_fits(
		function(k) {
			suppressWarnings(.rse428_scaled_fit(fetwfe, k, gls = FALSE))
		},
		.RSE428_SCALES
	)
	.rse428_expect_live(at(1))
	expect_lt(ncol(at(1)$internal$X_final), nrow(at(1)$internal$X_final))
	# Estimate only: SE reads the fused fit (unstandardized grid, #490);
	# looser tolerance covers the fixed ridge's deviation from OLS.
	.rse428_expect_equivariant(
		function(k) debiasedATT(at(k)),
		list(att = .rse428_q(1, function(x) x$att)),
		.RSE428_SCALES,
		tolerance = 1e-4
	)
})

test_that("a supplied lambda.max keeps its meaning on the BIC route: non-regression pin (#428)", {
	skip_if_not_installed("lme4")
	# Reference values pin un-whitened BIC scoring.
	fit <- .rse428_scaled_fit(
		fetwfe,
		1,
		lambda_selection = "bic",
		lambda.max = 2
	)
	expect_equal(fit$att_hat, -1.419548095357429, tolerance = .RSE428_TOL)
	expect_equal(fit$att_se, 0.1625774518422371, tolerance = .RSE428_TOL)
	expect_identical(fit$lambda_star_model_size, 23L)
	expect_equal(fit$lambda.max, 2, tolerance = 1e-12)
	# gBridge default lambda.min = 0.001 * lambda.max when n > p.
	expect_equal(fit$lambda.min, 0.002, tolerance = 1e-12)
})

test_that("a supplied lambda.min keeps its meaning on the BIC route: non-regression pin (#428)", {
	skip_if_not_installed("lme4")
	fit <- NULL
	expect_warning(
		fit <- .rse428_scaled_fit(
			fetwfe,
			1,
			lambda_selection = "bic",
			lambda.max = 2,
			lambda.min = 0.01
		),
		"Selected lambda_star equals the smallest penalty on the grid",
		fixed = TRUE
	)
	expect_equal(fit$lambda.min, 0.02, tolerance = 1e-12)
})

test_that(".bridge_response_scale() returns the noise SD, else the response SD, else 1 (#428)", {
	scale_of <- fetwfe:::.bridge_response_scale
	y <- c(1, 3)
	expect_identical(scale_of(4), 2)
	expect_identical(scale_of(0.25, y = y), 0.5)
	for (v in list(NA, NA_real_, 0, -1, Inf)) {
		expect_equal(
			scale_of(v, y = y),
			sqrt(2),
			info = sprintf("sig_eps_sq = %s", format(v))
		)
	}
	expect_identical(scale_of(NA_real_), 1)
	expect_identical(scale_of(), 1)
	expect_identical(scale_of(NA_real_, y = rep(3, 5)), 1)
})

test_that("fetwfe() rejects add_ridge = TRUE with gls = FALSE without a variance rationale (#428)", {
	msg <- msg_of(tryCatch(
		.rse428_scaled_fit(fetwfe, 1, add_ridge = TRUE, gls = FALSE),
		error = identity
	))
	expect_identical(
		msg,
		"fetwfe(): `add_ridge = TRUE` is not supported with `gls = FALSE`. Re-fit with `add_ridge = FALSE`."
	)
})

test_that("fetwfe() and betwfe() standardize by the sig_eps_sq their GLS step used (#428)", {
	skip_if_not_installed("lme4")
	# Record the sig_eps_sq passed to the dispatcher (equivariance alone can't tell).
	real <- fetwfe:::.bridge_response_scale
	for (est in c("fetwfe", "betwfe")) {
		rec <- new.env(parent = emptyenv())
		rec$sig_eps_sq <- list()
		fit <- testthat::with_mocked_bindings(
			.rse428_scaled_fit(get(est), 1),
			.bridge_response_scale = function(sig_eps_sq = NA_real_, y = NULL) {
				# Filter to dispatcher calls (degeneracy floor also calls this).
				from_dispatch <- any(vapply(
					sys.calls(),
					.ns_is_call_to,
					logical(1),
					fn = ".dispatch_bridge_selection"
				))
				if (from_dispatch) {
					rec$sig_eps_sq[[length(rec$sig_eps_sq) + 1L]] <- sig_eps_sq
				}
				real(sig_eps_sq, y)
			},
			.package = "fetwfe"
		)
		expect_false(
			isTRUE(all.equal(fit$sig_eps_sq, fit$sig_eps_c_sq)),
			info = est
		)
		expect_length(rec$sig_eps_sq, 1L)
		expect_identical(rec$sig_eps_sq, list(fit$sig_eps_sq), info = est)
	}
})

test_that("the bridge fits the GLS response divided by sqrt(sig_eps_sq) (#428)", {
	skip_if_not_installed("lme4")
	# Response SD is also equivariant; verify scaling by sqrt(sig_eps_sq).
	real_cv <- fetwfe:::getBetaCV
	real_bic <- fetwfe:::.fit_bridge_with_lambda_path
	for (est in c("fetwfe", "betwfe")) {
		for (route in c("cv", "bic")) {
			rec <- new.env(parent = emptyenv())
			fit <- testthat::with_mocked_bindings(
				.rse428_scaled_fit(get(est), 1, lambda_selection = route),
				getBetaCV = function(X_final_scaled, y_final, ...) {
					rec$y <- y_final
					real_cv(X_final_scaled, y_final, ...)
				},
				.fit_bridge_with_lambda_path = function(
					X_final_scaled,
					y_final,
					...
				) {
					rec$y <- y_final
					real_bic(X_final_scaled, y_final, ...)
				},
				.package = "fetwfe"
			)
			# Non-vacuity: confirm the full response vector was captured.
			expect_equal(length(rec$y), fit$N * fit$T, info = paste(est, route))
			expect_equal(
				as.numeric(rec$y) * sqrt(fit$sig_eps_sq),
				as.numeric(fit$internal$y_final),
				tolerance = 1e-12,
				info = paste(est, route)
			)
		}
	}
})

# High-dim (p >= NT) fixture for debiasedATT() and bootstrap bands.
.rse428_hd_sim <- function() {
	simulateData(
		genCoefs(
			G = 3,
			T = 5,
			d = 20,
			density = 0.08,
			eff_size = 6,
			seed = 11
		),
		N = 60,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 1001
	)
}

test_that("high dimensions, gls = TRUE with supplied variances: the fit, debiasedATT() and the bootstrap band are equivariant (#428)", {
	skip_on_cran()
	sim <- .rse428_hd_sim()
	at <- .rse428_fits(
		function(k) {
			.rse428_scaled_fit(
				fetwfe,
				k,
				sim = sim,
				sig_eps_sq = 0.5 * k^2,
				sig_eps_c_sq = 0.5 * k^2,
				ci_type = "pointwise"
			)
		},
		.RSE428_SCALES
	)
	ref <- at(1)
	expect_gte(ref$p, ref$N * ref$T)
	.rse428_expect_live(ref)
	.rse428_expect_nuisance_live(ref)
	.rse428_expect_equivariant(
		at,
		.rse428_fit_quantities(variances = FALSE),
		.RSE428_SCALES
	)
	.rse428_expect_equivariant(
		function(k) debiasedATT(at(k)),
		list(
			att = .rse428_q(1, function(x) x$att),
			se = .rse428_q(1, function(x) x$se),
			var_reg = .rse428_q(2, function(x) x$var_reg),
			var_weight = .rse428_q(2, function(x) x$var_weight)
		),
		.RSE428_SCALES
	)
	band <- .rse428_fits(
		function(k) simultaneousCIs(at(k), method = "bootstrap", seed = 1),
		.RSE428_SCALES
	)
	.rse428_expect_band_live(band(1)$adjusted_p_values)
	.rse428_expect_equivariant(band, .rse428_sci_quantities, .RSE428_SCALES)
})

test_that("high dimensions, gls = FALSE: debiasedATT() and the bootstrap band are equivariant (#428)", {
	skip_on_cran()
	sim <- .rse428_hd_sim()
	at <- .rse428_fits(
		function(k) .rse428_scaled_fit(fetwfe, k, sim = sim, gls = FALSE),
		.RSE428_SCALES
	)
	ref <- at(1)
	expect_gte(ref$p, ref$N * ref$T)
	.rse428_expect_nuisance_live(ref)
	# Skip debiasedATT()$se: V2 reads the fused fit (unstandardized grid, #490).
	.rse428_expect_equivariant(
		function(k) debiasedATT(at(k)),
		list(
			att = .rse428_q(1, function(x) x$att),
			var_reg = .rse428_q(2, function(x) x$var_reg)
		),
		.RSE428_SCALES
	)
	band <- .rse428_fits(
		function(k) simultaneousCIs(at(k), method = "bootstrap", seed = 1),
		.RSE428_SCALES
	)
	.rse428_expect_band_live(band(1)$adjusted_p_values)
	.rse428_expect_equivariant(band, .rse428_sci_quantities, .RSE428_SCALES)
})

.rse428_no_never_treated <- function() {
	sim <- .rse428_sim
	pd <- sim$pdata
	ever <- unique(pd[[sim$unit_var]][pd[[sim$treatment]] == 1])
	sim$pdata <- pd[pd[[sim$unit_var]] %in% ever, ]
	sim
}

# Assert exactly 1 truncation warning so extra warnings fail the test.
.rse428_fit_no_never_treated <- function(k, sim) {
	ws <- testthat::capture_warnings(
		fit <- .rse428_scaled_fit(
			fetwfe,
			k,
			sim = sim,
			allow_no_never_treated = TRUE,
			ci_type = "pointwise"
		)
	)
	expect_length(ws, 1L)
	expect_true(grepl("No never-treated units in input data", ws, fixed = TRUE))
	fit
}

.rse428_option_rows <- list(
	`fetwfe(se_type = "cluster")` = function(k) {
		.rse428_scaled_fit(
			fetwfe,
			k,
			se_type = "cluster",
			ci_type = "pointwise"
		)
	},
	`fetwfe(se_type = "conservative")` = function(k) {
		.rse428_scaled_fit(
			fetwfe,
			k,
			se_type = "conservative",
			ci_type = "pointwise"
		)
	},
	`fetwfe(fusion_structure = "event_study")` = function(k) {
		.rse428_scaled_fit(
			fetwfe,
			k,
			fusion_structure = "event_study",
			ci_type = "pointwise"
		)
	},
	`fetwfe(indep_counts)` = function(k) {
		.rse428_scaled_fit(
			fetwfe,
			k,
			indep_counts = .rse428_sim$indep_counts,
			ci_type = "pointwise"
		)
	},
	`fetwfe(allow_no_never_treated = TRUE)` = function(k) {
		.rse428_fit_no_never_treated(k, .rse428_no_never_treated())
	},
	`fetwfe(fusion_matrix = <identity>)` = function(k) {
		n_treat <- length(.rse428_shared("pointwise", 1)$treat_inds)
		.rse428_scaled_fit(
			fetwfe,
			k,
			fusion_matrix = diag(n_treat),
			ci_type = "pointwise"
		)
	},
	`betwfe(se_type = "cluster")` = function(k) {
		.rse428_scaled_fit(
			betwfe,
			k,
			se_type = "cluster",
			ci_type = "pointwise"
		)
	}
)
for (.rse428_row in names(.rse428_option_rows)) {
	test_that(sprintf("%s is equivariant (#428)", .rse428_row), {
		skip_if_not_installed("lme4")
		at <- .rse428_fits(
			.rse428_option_rows[[.rse428_row]],
			.RSE428_SCALES
		)
		.rse428_expect_live(at(1))
		.rse428_expect_equivariant(
			at,
			.rse428_fit_quantities(),
			.RSE428_SCALES
		)
	})
}

# Band routes reaching the degeneracy rule: cluster, conservative (p-values only),
# etwfe, and twfeCovs.
.rse428_band_rows <- list(
	`fetwfe(se_type = "cluster")` = list(
		make = function(k) .rse428_scaled_fit(fetwfe, k, se_type = "cluster"),
		penalized = TRUE
	),
	`fetwfe(se_type = "conservative")` = list(
		make = function(k) {
			.rse428_scaled_fit(fetwfe, k, se_type = "conservative")
		},
		penalized = TRUE
	),
	`etwfe()` = list(
		make = function(k) .rse428_scaled_fit(etwfe, k),
		penalized = FALSE
	),
	`twfeCovs()` = list(
		make = function(k) .rse428_scaled_fit(twfeCovs, k),
		penalized = FALSE
	)
)
for (.rse428_row in names(.rse428_band_rows)) {
	test_that(sprintf("the band of %s is equivariant (#489)", .rse428_row), {
		skip_if_not_installed("lme4")
		row <- .rse428_band_rows[[.rse428_row]]
		at <- .rse428_fits(row$make, .RSE428_SCALES)
		.rse428_expect_live(at(1), penalized = row$penalized)
		.rse428_expect_band_live(at(1)$catt_df$p_value)
		.rse428_expect_equivariant(at, .rse428_band_quantities, .RSE428_SCALES)
	})
}
