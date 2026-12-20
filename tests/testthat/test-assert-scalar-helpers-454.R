# Unit tests for .assert_scalar_*() helpers (R/utility.R) and fail-fast
# scalar-argument validation across genCoefs(), genCoefsCore(), simulateData(),
# and fetwfe() (#454, #464, #550, #612).

test_that(".assert_scalar_numeric() validates type, length, finiteness, bounds, and lazy msg", {
	vis <- withVisible(fetwfe:::.assert_scalar_numeric(2.5, "x"))
	expect_false(vis$visible)
	expect_identical(vis$value, 2.5)

	vis_int <- withVisible(fetwfe:::.assert_scalar_numeric(
		3L,
		"x",
		lo = 3,
		hi = 3
	))
	expect_false(vis_int$visible)
	expect_identical(vis_int$value, 3L)

	vis_null <- withVisible(
		fetwfe:::.assert_scalar_numeric(NULL, "x", allow_null = TRUE)
	)
	expect_false(vis_null$visible)
	expect_null(vis_null$value)

	vis_inf <- withVisible(
		fetwfe:::.assert_scalar_numeric(
			Inf,
			"x",
			lo = 0,
			lo_inclusive = FALSE,
			allow_inf = TRUE
		)
	)
	expect_false(vis_inf$visible)
	expect_identical(vis_inf$value, Inf)

	# Lazy `msg` evaluation on valid inputs (including allow_null = TRUE).
	expect_no_error(
		fetwfe:::.assert_scalar_numeric(
			1,
			"x",
			msg = stop("should not evaluate")
		)
	)
	expect_no_error(
		fetwfe:::.assert_scalar_numeric(
			NULL,
			"x",
			allow_null = TRUE,
			msg = stop("should not evaluate")
		)
	)

	# Default message templates across bound and option combinations.
	e_def <- tryCatch(
		fetwfe:::.assert_scalar_numeric(NA_real_, "x"),
		error = function(e) e
	)
	expect_identical(
		msg_of(e_def),
		"`x` must be a single finite numeric value."
	)
	expect_null(call_of(e_def))

	expect_error(
		fetwfe:::.assert_scalar_numeric(-1, "x", lo = 0),
		"`x` must be a single finite numeric value >= 0.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_numeric(0, "x", lo = 0, lo_inclusive = FALSE),
		"`x` must be a single finite numeric value > 0.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_numeric(2, "x", hi = 1),
		"`x` must be a single finite numeric value <= 1.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_numeric(1, "x", hi = 1, hi_inclusive = FALSE),
		"`x` must be a single finite numeric value < 1.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_numeric(
			0,
			"x",
			lo = 0,
			hi = 1,
			lo_inclusive = FALSE,
			hi_inclusive = TRUE
		),
		"`x` must be a single finite numeric value in (0, 1].",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_numeric(
			1,
			"x",
			lo = 0,
			hi = 1,
			lo_inclusive = TRUE,
			hi_inclusive = FALSE
		),
		"`x` must be a single finite numeric value in [0, 1).",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_numeric(
			-1,
			"x",
			lo = 0,
			allow_null = TRUE
		),
		"`x` must be NULL or a single finite numeric value >= 0.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_numeric(
			-Inf,
			"x",
			lo = 0,
			lo_inclusive = FALSE,
			allow_inf = TRUE
		),
		"`x` must be a single numeric value > 0.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_numeric(Inf, "x", fn_name = "foo"),
		"foo(): `x` must be a single finite numeric value.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_numeric(
			Inf,
			"x",
			fn_name = "foo",
			msg = "custom numeric error"
		),
		"foo(): custom numeric error",
		fixed = TRUE
	)

	# Invalid types, lengths, missing, and non-finite inputs.
	bad_vals <- list(
		NULL,
		numeric(0),
		integer(0),
		c(1, 2),
		NA,
		NA_real_,
		NA_integer_,
		NaN,
		Inf,
		-Inf,
		"1",
		TRUE,
		factor(1),
		list(1)
	)
	for (bad in bad_vals) {
		err <- tryCatch(
			fetwfe:::.assert_scalar_numeric(bad, "x"),
			error = function(e) e
		)
		expect_true(
			grepl(
				"`x` must be a single finite numeric value.",
				msg_of(err),
				fixed = TRUE
			),
			info = paste("value:", deparse1(bad), "--", msg_of(err))
		)
		expect_null(call_of(err), info = deparse1(bad))
	}

	# `allow_inf = TRUE` rejects `NA_real_`, `NaN`, and strict-bound `Inf`.
	for (bad in list(NA_real_, NaN, -Inf)) {
		err <- tryCatch(
			fetwfe:::.assert_scalar_numeric(
				bad,
				"x",
				lo = 0,
				lo_inclusive = FALSE,
				allow_inf = TRUE
			),
			error = function(e) e
		)
		expect_true(
			grepl(
				"`x` must be a single numeric value > 0.",
				msg_of(err),
				fixed = TRUE
			),
			info = deparse1(bad)
		)
		expect_null(call_of(err), info = deparse1(bad))
	}
	expect_error(
		fetwfe:::.assert_scalar_numeric(
			Inf,
			"x",
			hi = Inf,
			hi_inclusive = FALSE,
			allow_inf = TRUE
		),
		"`x` must be a single numeric value.",
		fixed = TRUE
	)
})

test_that(".assert_scalar_logical() validates logical scalars and lazy msg", {
	for (val in c(TRUE, FALSE)) {
		vis <- withVisible(fetwfe:::.assert_scalar_logical(val, "flag"))
		expect_false(vis$visible)
		expect_identical(vis$value, val)
		expect_no_error(
			fetwfe:::.assert_scalar_logical(
				val,
				"flag",
				msg = stop("should not evaluate")
			)
		)
	}

	expect_error(
		fetwfe:::.assert_scalar_logical(NA, "flag", fn_name = "foo"),
		"foo(): `flag` must be a single logical (TRUE or FALSE).",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_logical(
			"TRUE",
			"flag",
			fn_name = "foo",
			msg = "custom logical error"
		),
		"foo(): custom logical error",
		fixed = TRUE
	)

	bad_vals <- list(
		NULL,
		logical(0),
		c(TRUE, FALSE),
		NA,
		NA_real_,
		1,
		0,
		1L,
		"TRUE",
		list(TRUE)
	)
	for (bad in bad_vals) {
		err <- tryCatch(
			fetwfe:::.assert_scalar_logical(bad, "flag"),
			error = function(e) e
		)
		expect_identical(
			msg_of(err),
			"`flag` must be a single logical (TRUE or FALSE).",
			info = deparse1(bad)
		)
		expect_null(call_of(err), info = deparse1(bad))
	}
})

test_that(".assert_scalar_int() validates integer scalars, integer.max range, and lazy msg", {
	vis <- withVisible(fetwfe:::.assert_scalar_int(5, "k", lo = 1))
	expect_true(vis$visible)
	expect_identical(vis$value, 5L)

	expect_identical(
		fetwfe:::.assert_scalar_int(.Machine$integer.max, "k", lo = 1),
		.Machine$integer.max
	)
	expect_identical(
		fetwfe:::.assert_scalar_int(-.Machine$integer.max, "k"),
		-.Machine$integer.max
	)

	vis_null <- withVisible(
		fetwfe:::.assert_scalar_int(NULL, "k", allow_null = TRUE)
	)
	expect_false(vis_null$visible)
	expect_null(vis_null$value)

	# Lazy `msg` evaluation on valid inputs (including allow_null = TRUE).
	expect_no_error(
		fetwfe:::.assert_scalar_int(
			5,
			"k",
			lo = 1,
			msg = stop("should not evaluate")
		)
	)
	expect_no_error(
		fetwfe:::.assert_scalar_int(
			NULL,
			"k",
			allow_null = TRUE,
			msg = stop("should not evaluate")
		)
	)

	# Default messages across bound and allow_null variants.
	expect_error(
		fetwfe:::.assert_scalar_int(0, "k", lo = 1, fn_name = "foo"),
		"foo(): `k` must be a single positive integer.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_int(-1, "k", lo = 0),
		"`k` must be a single non-negative integer.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_int(1.5, "k"),
		"`k` must be a single integer.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_int(1.5, "k", allow_null = TRUE),
		"`k` must be NULL or a single integer.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_int(1, "k", lo = 2, hi = 10),
		"`k` must be a single integer in [2, 10].",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_int(1, "k", lo = 2),
		"`k` must be a single integer >= 2.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_int(11, "k", hi = 10),
		"`k` must be a single integer <= 10.",
		fixed = TRUE
	)

	# Custom `msg` applies to shape/bounds errors, never `.exceeds_integer_max()`.
	expect_error(
		fetwfe:::.assert_scalar_int(
			1.5,
			"k",
			lo = 1,
			fn_name = "foo",
			msg = "custom shape error"
		),
		"foo(): custom shape error",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assert_scalar_int(
			3e9,
			"k",
			lo = 1,
			fn_name = "foo",
			msg = "custom shape error"
		),
		"foo(): `k` must be within +/- .Machine$integer.max (2147483647); got 3000000000.",
		fixed = TRUE
	)

	# Shape/bound failures with lo = 1.
	shape_bad <- list(
		NULL,
		integer(0),
		numeric(0),
		c(1L, 2L),
		NA,
		NA_real_,
		NA_integer_,
		NaN,
		"1",
		TRUE,
		0,
		-1,
		-Inf,
		1.5,
		2147483647.5
	)
	for (bad in shape_bad) {
		err <- tryCatch(
			fetwfe:::.assert_scalar_int(bad, "k", lo = 1),
			error = function(e) e
		)
		expect_identical(
			msg_of(err),
			"`k` must be a single positive integer.",
			info = deparse1(bad)
		)
		expect_null(call_of(err), info = deparse1(bad))
	}

	# Integer-max range failures (zero coercion warnings).
	for (bad in list(2147483648, -2147483648, 3e9, -3e9, Inf, -Inf)) {
		err <- tryCatch(
			fetwfe:::.assert_scalar_int(bad, "k", fn_name = "foo"),
			error = function(e) e
		)
		expect_true(
			grepl(
				"foo(): `k` must be within +/- .Machine$integer.max (2147483647);",
				msg_of(err),
				fixed = TRUE
			),
			info = paste(deparse1(bad), "--", msg_of(err))
		)
		expect_null(call_of(err), info = deparse1(bad))
		expect_no_warning(
			try(
				fetwfe:::.assert_scalar_int(bad, "k", fn_name = "foo"),
				silent = TRUE
			)
		)
	}
})

test_that("genCoefs() and genCoefsCore() reject non-finite scalar arguments (#464)", {
	base <- list(G = 3, T = 5, d = 2, density = 0.5, eff_size = 1)
	cells <- list(
		list(
			id = "T = Inf",
			over = list(T = Inf),
			lit = "T must be a numeric value greater than or equal to 2"
		),
		list(
			id = "T = -Inf",
			over = list(T = -Inf),
			lit = "T must be a numeric value greater than or equal to 2"
		),
		list(
			id = "G = Inf",
			over = list(G = Inf),
			lit = "G must be a numeric value greater than or equal to 1 (at least one treated cohort)"
		),
		list(
			id = "G = -Inf",
			over = list(G = -Inf),
			lit = "G must be a numeric value greater than or equal to 1 (at least one treated cohort)"
		),
		list(
			id = "d = Inf",
			over = list(d = Inf),
			lit = "d must be a non-negative numeric value"
		),
		list(
			id = "d = -Inf",
			over = list(d = -Inf),
			lit = "d must be a non-negative numeric value"
		),
		list(
			id = "density = Inf",
			over = list(density = Inf),
			lit = "density must be numeric, greater than 0 and at most 1"
		),
		list(
			id = "density = -Inf",
			over = list(density = -Inf),
			lit = "density must be numeric, greater than 0 and at most 1"
		),
		list(
			id = "eff_size = Inf",
			over = list(eff_size = Inf),
			lit = "eff_size must be a numeric value"
		),
		list(
			id = "eff_size = -Inf",
			over = list(eff_size = -Inf),
			lit = "eff_size must be a numeric value"
		)
	)

	for (cell in cells) {
		args <- utils::modifyList(base, cell$over)
		e_gc <- tryCatch(do.call(genCoefs, args), error = function(e) e)
		e_core <- tryCatch(do.call(genCoefsCore, args), error = function(e) e)

		expect_true(
			grepl(cell$lit, msg_of(e_gc), fixed = TRUE),
			info = paste("genCoefs:", cell$id, "--", msg_of(e_gc))
		)
		expect_true(
			grepl(cell$lit, msg_of(e_core), fixed = TRUE),
			info = paste("genCoefsCore:", cell$id, "--", msg_of(e_core))
		)
		expect_identical(msg_of(e_gc), msg_of(e_core), info = cell$id)
		expect_null(call_of(e_gc), info = paste("genCoefs:", cell$id))
		expect_null(call_of(e_core), info = paste("genCoefsCore:", cell$id))
		expect_no_warning(try(do.call(genCoefs, args), silent = TRUE))
		expect_no_warning(try(do.call(genCoefsCore, args), silent = TRUE))
	}
})

test_that("genCoefs() rejects NA, NaN, and non-finite assignment strengths with call. = FALSE (#550)", {
	ok <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 1,
		assignment_type = "multinomial",
		assignment_strength = 1,
		assignment_interactions = list(c(1, 2)),
		assignment_interaction_strength = 0.5,
		seed = 1L
	)
	expect_s3_class(ok, "FETWFE_coefs")

	bad_strengths <- list(NA_real_, NaN, Inf, -Inf, -1)
	for (bad in bad_strengths) {
		e_s <- tryCatch(
			genCoefs(
				G = 3,
				T = 5,
				d = 2,
				density = 0.5,
				eff_size = 1,
				assignment_type = "multinomial",
				assignment_strength = bad,
				seed = 1L
			),
			error = function(e) e
		)
		expect_identical(
			msg_of(e_s),
			"assignment_strength must be a non-negative numeric scalar",
			info = deparse1(bad)
		)
		expect_null(call_of(e_s), info = deparse1(bad))

		e_is <- tryCatch(
			genCoefs(
				G = 3,
				T = 5,
				d = 2,
				density = 0.5,
				eff_size = 1,
				assignment_type = "multinomial",
				assignment_strength = 1,
				assignment_interactions = list(c(1, 2)),
				assignment_interaction_strength = bad,
				seed = 1L
			),
			error = function(e) e
		)
		expect_identical(
			msg_of(e_is),
			"assignment_interaction_strength must be a non-negative numeric scalar (or NULL)",
			info = deparse1(bad)
		)
		expect_null(call_of(e_is), info = deparse1(bad))
	}

	e_null <- tryCatch(
		genCoefs(
			G = 3,
			T = 5,
			d = 2,
			density = 0.5,
			eff_size = 1,
			assignment_type = "multinomial",
			assignment_strength = NULL,
			seed = 1L
		),
		error = function(e) e
	)
	expect_identical(
		msg_of(e_null),
		"assignment_strength must be a non-negative numeric scalar"
	)
	expect_null(call_of(e_null))

	ok_null_int <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 1,
		assignment_type = "multinomial",
		assignment_strength = 1,
		assignment_interactions = list(c(1, 2)),
		assignment_interaction_strength = NULL,
		seed = 1L
	)
	expect_s3_class(ok_null_int, "FETWFE_coefs")
})

test_that("genCoefs() and genCoefsCore() reject out-of-range n_signal_cohorts without coercion warnings (#454)", {
	for (bad in list(3e9, Inf)) {
		e_gc <- tryCatch(
			genCoefs(
				G = 3,
				T = 5,
				d = 2,
				density = 0.5,
				eff_size = 1,
				n_signal_cohorts = bad,
				seed = 1L
			),
			error = function(e) e
		)
		e_core <- tryCatch(
			genCoefsCore(
				G = 3,
				T = 5,
				d = 2,
				density = 0.5,
				eff_size = 1,
				n_signal_cohorts = bad,
				seed = 1L
			),
			error = function(e) e
		)
		lit <- "genCoefs(): `n_signal_cohorts` must be within +/- .Machine$integer.max (2147483647);"
		expect_true(
			grepl(lit, msg_of(e_gc), fixed = TRUE),
			info = deparse1(bad)
		)
		expect_true(
			grepl(lit, msg_of(e_core), fixed = TRUE),
			info = deparse1(bad)
		)
		expect_identical(msg_of(e_gc), msg_of(e_core), info = deparse1(bad))
		expect_null(call_of(e_gc), info = deparse1(bad))
		expect_null(call_of(e_core), info = deparse1(bad))
		expect_no_warning(
			try(
				genCoefs(
					G = 3,
					T = 5,
					d = 2,
					density = 0.5,
					eff_size = 1,
					n_signal_cohorts = bad,
					seed = 1L
				),
				silent = TRUE
			)
		)
		expect_no_warning(
			try(
				genCoefsCore(
					G = 3,
					T = 5,
					d = 2,
					density = 0.5,
					eff_size = 1,
					n_signal_cohorts = bad,
					seed = 1L
				),
				silent = TRUE
			)
		)
	}
})

test_that("simulateData() rejects NA, NaN, and non-finite scalar arguments with call. = FALSE (#612)", {
	cf <- genCoefs(G = 2, T = 5, d = 2, density = 0.5, eff_size = 1, seed = 1L)
	base <- list(
		coefs_obj = cf,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1L
	)

	cases <- list(
		list(
			arg = "N",
			vals = list(NA_real_, NaN, Inf, -Inf, 0, -1),
			lit = "N must be a positive numeric value"
		),
		list(
			arg = "sig_eps_sq",
			vals = list(NA_real_, NaN, Inf, -Inf, 0, -1),
			lit = "sig_eps_sq must be a positive numeric value"
		),
		list(
			arg = "sig_eps_c_sq",
			vals = list(NA_real_, NaN, Inf, -Inf, -0.1),
			lit = "sig_eps_c_sq must be a non-negative numeric value"
		)
	)

	for (cs in cases) {
		for (bad in cs$vals) {
			args <- base
			args[[cs$arg]] <- bad
			err <- tryCatch(do.call(simulateData, args), error = function(e) e)
			expect_identical(
				msg_of(err),
				cs$lit,
				info = paste(cs$arg, "=", deparse1(bad))
			)
			expect_null(
				call_of(err),
				info = paste(cs$arg, "=", deparse1(bad))
			)
			expect_no_warning(try(do.call(simulateData, args), silent = TRUE))
		}
	}
})

test_that("fetwfe() rejects invalid gls values at entry with call. = FALSE (#454)", {
	bad_vals <- list(NA, 1, 0, "TRUE", c(TRUE, FALSE), logical(0), NULL)
	for (bad in bad_vals) {
		err <- tryCatch(
			fetwfe(
				pdata = NULL,
				time_var = "t",
				unit_var = "u",
				treatment = "w",
				response = "y",
				gls = bad
			),
			error = function(e) e
		)
		expect_identical(
			msg_of(err),
			"fetwfe(): `gls` must be a single logical (TRUE or FALSE).",
			info = deparse1(bad)
		)
		expect_null(call_of(err), info = deparse1(bad))
	}
})
