library(testthat)
library(fetwfe)

# Behavioral tests for `.floor_cohort_prob_var()` across its four sites:
#   1. `.assemble_joint_cov_var2()` (`Sigma_2`, only site on the simultaneous-band
#      path, so only site carrying the `ci_type = "pointwise"` remedy)
#   2. `getSecondVarTermOLS()` (`att_var_2`, OLS estimators)
#   3. `getSecondVarTermDataApp()` (`att_var_2`, `fetwfe`)
#   4. `.event_study_var2()` (`var_2_e`, per pooled event time)
# Message assertions use `fixed = TRUE` and full closing-quote site labels
# (sites 2 and 3 share the `att_var_2` suffix). `.floor_cohort_prob_var()` is
# outside `test-cluster_floor.R`'s `.clf_floor_fns`, so this file tests its behavior.

skip_on_cran()

.CPF474_SIGMA2 <- "site 'assemble_joint_cov_var2/Sigma_2'"
.CPF474_OLS <- "site 'getSecondVarTermOLS/att_var_2'"
.CPF474_DATAAPP <- "site 'getSecondVarTermDataApp/att_var_2'"
.CPF474_ES <- "site 'event_study_var2/var_2_e'"
.CPF474_REMEDY <- "refit with ci_type = \"pointwise\""
.CPF474_SUBJECT <- "cohort-probability variance"
# Catastrophic tier opens with sentence-cased subject.
.CPF474_SUBJECT_CAP <- "Cohort-probability variance"

# On this fixture, negating Sigma_pi_hat scales the form linearly: 1 warns, 1e4 errors.
.CPF474_WARN_SCALE <- 1
.CPF474_ERR_SCALE <- 1e4
# Direct `simultaneousCIs()` needs a gentler scale: off-diagonals are not
# floored, so `scale = 1` trips the PSD guard on `Sigma` and errors.
.CPF474_WARN_SCALE_DIRECT <- 1e-3

.cpf474_orig <- fetwfe:::.multinomial_cov

# Negate `Sigma_pi_hat` only under `gate_fn` (site fn for sites 2-4; band
# caller for site 1) so earlier sites do not fire first.
.cpf474_neg <- function(gate_fn, scale) {
	force(gate_fn)
	force(scale)
	function(probs) {
		out <- .cpf474_orig(probs)
		if (.cpf474_on_gate(gate_fn)) {
			out <- -scale * out
		}
		out
	}
}

# Reference mock: zeroes `Sigma_pi_hat` at `gate_fn` to obtain `sqrt(var_1(e))`
# through the real path without relying on the floor.
.cpf474_zero <- function(gate_fn) {
	force(gate_fn)
	function(probs) {
		out <- .cpf474_orig(probs)
		if (.cpf474_on_gate(gate_fn)) {
			out <- 0 * out
		}
		out
	}
}

.cpf474_on_gate <- function(gate_fn) {
	any(vapply(
		sys.calls(),
		function(cl) identical(deparse(cl[[1]])[1], gate_fn),
		logical(1)
	))
}

.cpf474_cache <- new.env(parent = emptyenv())

.cpf474_build <- function(name) {
	sim <- simulateData(
		genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2, seed = 7),
		N = 200,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 7
	)
	switch(
		name,
		sim = sim,
		fetwfe = fetwfeWithSimulatedData(sim, se_type = "cluster"),
		etwfe = etwfeWithSimulatedData(sim, se_type = "cluster"),
		betwfe = betwfeWithSimulatedData(sim, se_type = "cluster"),
		# Conservative Cauchy-Schwarz branch requires `indep_counts = NA`
		# (otherwise `fetwfeWithSimulatedData()` sets `indep_counts_used = TRUE`).
		conservative = fetwfe(
			pdata = sim$pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			response = sim$response,
			covs = sim$covs,
			indep_counts = NA,
			se_type = "conservative",
			sig_eps_sq = sim$sig_eps_sq,
			sig_eps_c_sq = sim$sig_eps_c_sq
		),
		stop("unknown fixture: ", name)
	)
}

.cpf474 <- function(name) {
	if (!exists(name, envir = .cpf474_cache, inherits = FALSE)) {
		assign(name, .cpf474_build(name), envir = .cpf474_cache)
	}
	get(name, envir = .cpf474_cache, inherits = FALSE)
}

.cpf474_skip <- function() {
	skip_if(
		packageVersion("testthat") < "3.2.0",
		"with_mocked_bindings() requires testthat >= 3.2.0"
	)
}

# Collect warnings (muffled) and errors under a gated mock; `warn = 2` tests
# call bare instead so muffling does not defeat warnings-as-errors.
.cpf474_run <- function(mock, expr_fn) {
	ws <- list()
	err <- NULL
	testthat::with_mocked_bindings(
		withCallingHandlers(
			tryCatch(expr_fn(), error = function(e) err <<- e),
			warning = function(w) {
				ws[[length(ws) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		),
		.multinomial_cov = mock,
		.package = "fetwfe"
	)
	list(ws = ws, err = err)
}

# Filter to floor-family warnings by class.
.cpf474_floor_ws <- function(r) {
	Filter(function(w) inherits(w, "fetwfe_negative_variance_floored"), r$ws)
}

test_that("site 2 fires both tiers at fit time on the OLS family (#474)", {
	.cpf474_skip()
	sim <- .cpf474("sim")

	fits <- list(
		etwfe = function() etwfeWithSimulatedData(sim, se_type = "cluster"),
		betwfe = function() betwfeWithSimulatedData(sim, se_type = "cluster"),
		twfeCovs = function() {
			twfeCovsWithSimulatedData(sim, se_type = "cluster")
		}
	)

	for (nm in names(fits)) {
		r <- .cpf474_run(
			.cpf474_neg("getSecondVarTermOLS", .CPF474_WARN_SCALE),
			fits[[nm]]
		)
		fws <- .cpf474_floor_ws(r)
		expect_gt(length(fws), 0L)
		msg <- conditionMessage(fws[[1]])
		expect_s3_class(fws[[1]], "fetwfe_negative_variance_floored")
		expect_true(grepl(.CPF474_OLS, msg, fixed = TRUE))
		expect_true(grepl(.CPF474_SUBJECT, msg, fixed = TRUE))
		expect_false(grepl(.CPF474_DATAAPP, msg, fixed = TRUE))

		r <- .cpf474_run(
			.cpf474_neg("getSecondVarTermOLS", .CPF474_ERR_SCALE),
			fits[[nm]]
		)
		expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
		emsg <- conditionMessage(r$err)
		expect_true(grepl(.CPF474_OLS, emsg, fixed = TRUE))
		expect_true(grepl("catastrophically negative", emsg, fixed = TRUE))
		expect_true(grepl("entries below -1 (indices", emsg, fixed = TRUE))
		# Not on the simultaneous-band path, so the pointwise remedy must be absent.
		expect_false(grepl(.CPF474_REMEDY, emsg, fixed = TRUE))
	}
})

test_that("site 3 fires both tiers at fit time on fetwfe (#474)", {
	.cpf474_skip()
	sim <- .cpf474("sim")
	fit_it <- function() fetwfeWithSimulatedData(sim, se_type = "cluster")

	r <- .cpf474_run(
		.cpf474_neg("getSecondVarTermDataApp", .CPF474_WARN_SCALE),
		fit_it
	)
	fws <- .cpf474_floor_ws(r)
	expect_gt(length(fws), 0L)
	msg <- conditionMessage(fws[[1]])
	expect_s3_class(fws[[1]], "fetwfe_negative_variance_floored")
	expect_true(grepl(.CPF474_DATAAPP, msg, fixed = TRUE))
	expect_true(grepl(.CPF474_SUBJECT, msg, fixed = TRUE))
	expect_false(grepl(.CPF474_OLS, msg, fixed = TRUE))

	r <- .cpf474_run(
		.cpf474_neg("getSecondVarTermDataApp", .CPF474_ERR_SCALE),
		fit_it
	)
	expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
	emsg <- conditionMessage(r$err)
	expect_true(grepl(.CPF474_DATAAPP, emsg, fixed = TRUE))
	expect_true(grepl("catastrophically negative", emsg, fixed = TRUE))
	expect_false(grepl(.CPF474_OLS, emsg, fixed = TRUE))
	expect_false(grepl(.CPF474_REMEDY, emsg, fixed = TRUE))
})

test_that("site 3 fires at fit time on se_type = default, ci_type = pointwise (#474)", {
	.cpf474_skip()
	sim <- .cpf474("sim")
	fit_it <- function() {
		fetwfeWithSimulatedData(
			sim,
			se_type = "default",
			ci_type = "pointwise"
		)
	}

	expect_no_error(fit_it())

	r <- .cpf474_run(
		.cpf474_neg("getSecondVarTermDataApp", .CPF474_WARN_SCALE),
		fit_it
	)
	fws <- .cpf474_floor_ws(r)
	expect_gt(length(fws), 0L)
	expect_s3_class(fws[[1]], "fetwfe_negative_variance_floored")
	expect_true(grepl(
		.CPF474_DATAAPP,
		conditionMessage(fws[[1]]),
		fixed = TRUE
	))

	r <- .cpf474_run(
		.cpf474_neg("getSecondVarTermDataApp", .CPF474_ERR_SCALE),
		fit_it
	)
	expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
	emsg <- conditionMessage(r$err)
	expect_true(grepl(.CPF474_DATAAPP, emsg, fixed = TRUE))
	expect_false(grepl(.CPF474_REMEDY, emsg, fixed = TRUE))
})

test_that("site 4 fires both tiers via eventStudy on etwfe and betwfe fits (#474)", {
	.cpf474_skip()

	for (nm in c("etwfe", "betwfe")) {
		fit <- .cpf474(nm)

		clean <- eventStudy(fit)
		n_pooled <- sum(clean$n_cohorts > 1L)
		expect_gt(n_pooled, 0L)

		r <- .cpf474_run(
			.cpf474_neg(".event_study_var2", .CPF474_WARN_SCALE),
			function() eventStudy(fit)
		)
		fws <- .cpf474_floor_ws(r)
		expect_length(fws, n_pooled)
		msg <- conditionMessage(fws[[1]])
		expect_s3_class(fws[[1]], "fetwfe_negative_variance_floored")
		expect_true(grepl(.CPF474_ES, msg, fixed = TRUE))
		expect_true(grepl(.CPF474_SUBJECT, msg, fixed = TRUE))
		expect_false(grepl(.CPF474_OLS, msg, fixed = TRUE))

		r <- .cpf474_run(
			.cpf474_neg(".event_study_var2", .CPF474_ERR_SCALE),
			function() eventStudy(fit)
		)
		expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
		emsg <- conditionMessage(r$err)
		expect_true(grepl(.CPF474_ES, emsg, fixed = TRUE))
		expect_false(grepl(.CPF474_OLS, emsg, fixed = TRUE))
		expect_false(grepl(.CPF474_REMEDY, emsg, fixed = TRUE))
	}
})

# `.event_study_var2()` is called once per event time; singleton event times
# return structural 0, so the warning count equals `sum(n_cohorts > 1)`.
test_that("site 4 fires both tiers via eventStudy on a fetwfe fit (#474)", {
	.cpf474_skip()
	fit <- .cpf474("fetwfe")

	clean <- eventStudy(fit)
	n_pooled <- sum(clean$n_cohorts > 1L)
	expect_gt(n_pooled, 0L)

	r <- .cpf474_run(
		.cpf474_neg(".event_study_var2", .CPF474_WARN_SCALE),
		function() eventStudy(fit)
	)
	fws <- .cpf474_floor_ws(r)
	expect_length(fws, n_pooled)
	msg <- conditionMessage(fws[[1]])
	expect_s3_class(fws[[1]], "fetwfe_negative_variance_floored")
	expect_true(grepl(.CPF474_ES, msg, fixed = TRUE))
	expect_true(grepl(.CPF474_SUBJECT, msg, fixed = TRUE))

	r <- .cpf474_run(
		.cpf474_neg(".event_study_var2", .CPF474_ERR_SCALE),
		function() eventStudy(fit)
	)
	expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
	expect_true(grepl(.CPF474_ES, conditionMessage(r$err), fixed = TRUE))
	expect_false(grepl(.CPF474_REMEDY, conditionMessage(r$err), fixed = TRUE))
})

# Renderers wrap `eventStudy()` in `.event_study_quiet()`, which muffles only
# `fetwfe_highdim_postselection_band`. Call bare under `warn = 2` so a blanket
# muffle would be caught.
test_that("site 4 reaches print/summary through eventStudy (#474)", {
	.cpf474_skip()
	fit <- .cpf474("fetwfe")

	for (render in list(
		function() capture.output(print(fit)),
		function() capture.output(print(summary(fit)))
	)) {
		r <- .cpf474_run(
			.cpf474_neg(".event_study_var2", .CPF474_ERR_SCALE),
			render
		)
		expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
		expect_true(grepl(.CPF474_ES, conditionMessage(r$err), fixed = TRUE))
		expect_false(grepl(
			.CPF474_REMEDY,
			conditionMessage(r$err),
			fixed = TRUE
		))
	}

	old <- options(warn = 2)
	on.exit(options(old), add = TRUE)
	for (render in list(
		function() capture.output(print(fit)),
		function() capture.output(print(summary(fit)))
	)) {
		err <- testthat::with_mocked_bindings(
			tryCatch(render(), error = function(e) e),
			.multinomial_cov = .cpf474_neg(
				".event_study_var2",
				.CPF474_WARN_SCALE
			),
			.package = "fetwfe"
		)
		expect_s3_class(err, "error")
		expect_true(grepl(.CPF474_ES, conditionMessage(err), fixed = TRUE))
		expect_true(grepl(
			"clipped to 0 (indices",
			conditionMessage(err),
			fixed = TRUE
		))
	}
})

# Pin the floored SE value (`sqrt(var_1(e))` from zeroing `Sigma_pi_hat`), not
# just finiteness.
test_that("a negative var_2(e) is floored, not NaN'd, on the default branch (#474)", {
	.cpf474_skip()
	fit <- .cpf474("fetwfe")

	ref <- testthat::with_mocked_bindings(
		eventStudy(fit),
		.multinomial_cov = .cpf474_zero(".event_study_var2"),
		.package = "fetwfe"
	)
	# Confirm `var_2(e)` is non-zero and `var_1(e) > 0` on this fixture.
	clean <- eventStudy(fit)
	expect_false(isTRUE(all.equal(clean$se, ref$se)))
	expect_true(all(ref$se > 0))

	got <- testthat::with_mocked_bindings(
		suppressWarnings(eventStudy(fit)),
		.multinomial_cov = .cpf474_neg(
			".event_study_var2",
			.CPF474_WARN_SCALE
		),
		.package = "fetwfe"
	)
	expect_false(any(is.nan(got$se)))
	expect_equal(got$se, ref$se)
})

# Conservative branch computes `var_1 + var_2 + 2 * sqrt(var_1 * var_2)`, so
# any negative `var_2(e)` yields NaN when `var_1(e) > 0`.
test_that("a negative var_2(e) does not NaN the conservative branch (#474)", {
	.cpf474_skip()
	fit <- .cpf474("conservative")
	expect_false(isTRUE(fit$indep_counts_used))

	ref <- testthat::with_mocked_bindings(
		eventStudy(fit),
		.multinomial_cov = .cpf474_zero(".event_study_var2"),
		.package = "fetwfe"
	)
	clean <- eventStudy(fit)
	expect_false(isTRUE(all.equal(clean$se, ref$se)))
	# Need var_1(e) > 0 (at 0, sqrt(0 * neg) is 0, not NaN).
	expect_true(all(ref$se > 0))

	got <- testthat::with_mocked_bindings(
		suppressWarnings(eventStudy(fit)),
		.multinomial_cov = .cpf474_neg(
			".event_study_var2",
			.CPF474_WARN_SCALE
		),
		.package = "fetwfe"
	)
	expect_false(any(is.nan(got$se)))
	expect_equal(got$se, ref$se)
})

# Site 1 inside `.fit_band_for_family()`'s protected region via renderers
# (gated on `.event_study_simultaneous_bounds`, since fit-time uses `"cohort"`).
# Pins both `.fit_band_for_family()` re-raises for this family.
test_that("site 1 survives the renderer band route in both tiers (#474)", {
	.cpf474_skip()
	fit <- .cpf474("fetwfe")

	for (render in list(
		function() capture.output(print(fit)),
		function() capture.output(print(summary(fit)))
	)) {
		r <- .cpf474_run(
			.cpf474_neg(
				".event_study_simultaneous_bounds",
				.CPF474_WARN_SCALE
			),
			render
		)
		fws <- .cpf474_floor_ws(r)
		expect_gt(length(fws), 0L)
		hit <- Filter(
			function(w) {
				grepl(.CPF474_SIGMA2, conditionMessage(w), fixed = TRUE)
			},
			fws
		)
		expect_gt(length(hit), 0L)
		expect_s3_class(hit[[1]], "fetwfe_negative_variance_floored")
		# Subject noun distinguishes `.floor_cohort_prob_var()` from
		# `.floor_variance_diag()` on this route.
		expect_true(grepl(
			.CPF474_SUBJECT,
			conditionMessage(hit[[1]]),
			fixed = TRUE
		))

		r <- .cpf474_run(
			.cpf474_neg(".event_study_simultaneous_bounds", .CPF474_ERR_SCALE),
			render
		)
		expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
		emsg <- conditionMessage(r$err)
		expect_true(grepl(.CPF474_SIGMA2, emsg, fixed = TRUE))
		expect_true(grepl(.CPF474_SUBJECT_CAP, emsg, fixed = TRUE))
		# Remedy clause is present here (unlike sites 2-4).
		expect_true(grepl(.CPF474_REMEDY, emsg, fixed = TRUE))
	}
})

# Call bare under `warn = 2` to pin the `pending_floor` re-raise loop.
test_that("warn = 2 keeps site 1 loud on the renderer route (#474)", {
	.cpf474_skip()
	fit <- .cpf474("fetwfe")

	old <- options(warn = 2)
	on.exit(options(old), add = TRUE)

	err <- testthat::with_mocked_bindings(
		tryCatch(capture.output(print(fit)), error = function(e) e),
		.multinomial_cov = .cpf474_neg(
			".event_study_simultaneous_bounds",
			.CPF474_WARN_SCALE
		),
		.package = "fetwfe"
	)
	expect_s3_class(err, "error")
	expect_true(grepl(.CPF474_SIGMA2, conditionMessage(err), fixed = TRUE))
	expect_true(grepl(
		"clipped to 0 (indices",
		conditionMessage(err),
		fixed = TRUE
	))
})

# Split out so machines without Suggested `ggplot2` skip only `plot()`.
test_that("plot() stays loud on the cohort-probability breakdown (#474)", {
	.cpf474_skip()
	skip_if_not_installed("ggplot2")
	fit <- .cpf474("fetwfe")

	r <- .cpf474_run(
		.cpf474_neg(".event_study_simultaneous_bounds", .CPF474_ERR_SCALE),
		function() print(plot(fit, type = "event"))
	)
	expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
	expect_true(grepl(.CPF474_SIGMA2, conditionMessage(r$err), fixed = TRUE))
	expect_true(grepl(.CPF474_REMEDY, conditionMessage(r$err), fixed = TRUE))

	r <- .cpf474_run(
		.cpf474_neg(".event_study_var2", .CPF474_ERR_SCALE),
		function() print(plot(fit, type = "event"))
	)
	expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
	expect_true(grepl(.CPF474_ES, conditionMessage(r$err), fixed = TRUE))
})

# Direct `simultaneousCIs()` route (outside `.fit_band_for_family()`).
test_that("site 1 fires on a direct simultaneousCIs call (#474)", {
	.cpf474_skip()
	fit <- .cpf474("fetwfe")

	r <- .cpf474_run(
		.cpf474_neg(".simultaneous_cis_impl", .CPF474_WARN_SCALE_DIRECT),
		function() {
			suppressMessages(simultaneousCIs(fit, family = "event_study"))
		}
	)
	expect_null(r$err)
	fws <- .cpf474_floor_ws(r)
	expect_length(fws, 1L)
	msg <- conditionMessage(fws[[1]])
	expect_true(grepl(.CPF474_SIGMA2, msg, fixed = TRUE))
	expect_true(grepl(.CPF474_SUBJECT, msg, fixed = TRUE))

	r <- .cpf474_run(
		.cpf474_neg(".simultaneous_cis_impl", .CPF474_ERR_SCALE),
		function() {
			suppressMessages(simultaneousCIs(fit, family = "event_study"))
		}
	)
	expect_s3_class(r$err, "fetwfe_negative_variance_catastrophic")
	emsg <- conditionMessage(r$err)
	expect_true(grepl(.CPF474_SIGMA2, emsg, fixed = TRUE))
	expect_true(grepl(.CPF474_REMEDY, emsg, fixed = TRUE))
})

# Fit-time band uses `"cohort"`, where every `J_k` is identically zero so site 1
# cannot fire. Check unfloored `J_list` directly (a floored `diag(Sigma_2)` would
# mask negative entries).
test_that("the cohort family's Sigma_2 Jacobians are identically zero (#474)", {
	d_inv <- matrix(seq_len(20 * 4) / 7, nrow = 20, ncol = 4)
	args <- list(
		K = 3L,
		G = 3L,
		T = 6L,
		cohort_offsets_int = c(2L, 3L, 4L),
		first_inds = c(1L, 7L, 13L),
		cohort_probs_overall = c(0.3, 0.3, 0.4),
		d_inv_treat_sel = d_inv
	)

	j_cohort <- do.call(
		fetwfe:::.build_j_list_for_family,
		c(list(family = "cohort"), args)
	)
	expect_length(j_cohort, args$K)
	expect_true(all(vapply(
		j_cohort,
		function(m) all(m == 0),
		logical(1)
	)))

	# Confirm builder produces non-zero Jacobians for `"event_study"`.
	j_es <- do.call(
		fetwfe:::.build_j_list_for_family,
		c(list(family = "event_study"), utils::modifyList(args, list(K = 5L)))
	)
	expect_true(any(vapply(j_es, function(m) any(m != 0), logical(1))))

	# Corroboration: assembled diagonal is also zero.
	sigma_pi <- fetwfe:::.multinomial_cov(args$cohort_probs_overall)
	diag_2 <- diag(fetwfe:::.assemble_joint_cov_var2(
		J_list = j_cohort,
		theta_sel = seq_len(ncol(d_inv)) / 3,
		Sigma_pi_hat = sigma_pi,
		N = 200L,
		T = args$T
	))
	expect_true(all(diag_2 == 0))
})
