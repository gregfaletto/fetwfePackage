# Regression tests for restricting the bridge exponent `q` to `(0, 1]` (#606).

.q606_sim <- local({
	coefs <- genCoefs(
		G = 2,
		T = 4,
		d = 1,
		density = 0.5,
		eff_size = 1.5,
		seed = 606
	)
	simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 606
	)
})

.q606_call_door <- function(door, q, ...) {
	sim <- .q606_sim
	switch(
		door,
		fetwfe = fetwfe(
			pdata = sim$pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			covs = sim$covs,
			response = sim$response,
			sig_eps_sq = sim$sig_eps_sq,
			sig_eps_c_sq = sim$sig_eps_c_sq,
			q = q,
			...
		),
		fetwfeWithSimulatedData = fetwfeWithSimulatedData(sim, q = q, ...),
		betwfe = betwfe(
			pdata = sim$pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			covs = sim$covs,
			response = sim$response,
			sig_eps_sq = sim$sig_eps_sq,
			sig_eps_c_sq = sim$sig_eps_c_sq,
			q = q,
			...
		),
		betwfeWithSimulatedData = betwfeWithSimulatedData(sim, q = q, ...)
	)
}

test_that("finite q > 1 is rejected cleanly without printing 'got 1' across all four exported doors (#606)", {
	doors <- c(
		"fetwfe",
		"fetwfeWithSimulatedData",
		"betwfe",
		"betwfeWithSimulatedData"
	)
	q_eps <- (0.1 + 0.2) / 0.3
	bad_q_gt1 <- list(2, 2L, 1.5, 1 + 1e-8, q_eps)

	for (door in doors) {
		for (qv in bad_q_gt1) {
			err <- expect_error(.q606_call_door(door, q = qv))
			msg <- conditionMessage(err)
			expect_match(msg, "q must be in (0, 1]", fixed = TRUE)
			expect_match(msg, "q > 1 is not currently supported", fixed = TRUE)
			expect_no_match(msg, "add_ridge", fixed = TRUE)
			if (identical(qv, 1 + 1e-8)) {
				expect_match(msg, "got 1.00000001 (", fixed = TRUE)
				expect_no_match(msg, "got 1 (", fixed = TRUE)
			}
			if (identical(qv, q_eps)) {
				expect_no_match(msg, "got 1 (", fixed = TRUE)
				expect_match(msg, "got 1.0000000000000002 (", fixed = TRUE)
			}
		}
	}

	old_opts <- options(scipen = -9)
	on.exit(options(old_opts), add = TRUE)
	for (qv in list(q_eps, 1 + 1e-15)) {
		err <- expect_error(.q606_call_door("fetwfe", q = qv))
		msg <- conditionMessage(err)
		expect_no_match(msg, "got 1e+00 (", fixed = TRUE)
		expect_no_match(msg, "got 1 (", fixed = TRUE)
		expect_match(msg, "got 1.00000000000000", fixed = TRUE)
	}
})

test_that("q <= 0 and non-finite q are rejected cleanly without the q > 1 parenthetical (#606)", {
	bad_q_nonpos_nonfinite <- list(
		0,
		-0.5,
		NA_real_,
		NA_integer_,
		NaN,
		Inf,
		-Inf
	)

	for (door in c("fetwfe", "betwfe")) {
		for (qv in bad_q_nonpos_nonfinite) {
			err <- expect_error(.q606_call_door(door, q = qv))
			msg <- conditionMessage(err)
			expect_match(msg, "q must be in (0, 1]", fixed = TRUE)
			expect_no_match(msg, "not currently supported", fixed = TRUE)
			expect_no_match(
				msg,
				"missing value where TRUE/FALSE needed",
				fixed = TRUE
			)
		}
	}

	old_opts <- options(OutDec = ",")
	on.exit(options(old_opts), add = TRUE)
	err <- expect_error(.q606_call_door("fetwfe", q = -0.5))
	expect_match(conditionMessage(err), "got -0.5", fixed = TRUE)
})

test_that("wrong-type and wrong-length q are rejected with type/length message (#606)", {
	bad_q_type <- list(NA, integer(0), c(0.5, 1))

	for (door in c("fetwfe", "betwfe")) {
		for (qv in bad_q_type) {
			err <- expect_error(.q606_call_door(door, q = qv))
			msg <- conditionMessage(err)
			expect_match(msg, "q must be a single numeric", fixed = TRUE)
		}
	}
})

test_that("boundary q = 1, integer q = 1L, and q = 0.5 work on both cv and bic routes (#606)", {
	for (sel in c("cv", "bic")) {
		extra <- if (sel == "cv") list(cv_seed = 606L) else list()

		f_1 <- do.call(
			fetwfeWithSimulatedData,
			c(list(.q606_sim, q = 1, lambda_selection = sel), extra)
		)
		f_1L <- do.call(
			fetwfeWithSimulatedData,
			c(list(.q606_sim, q = 1L, lambda_selection = sel), extra)
		)
		f_05 <- do.call(
			fetwfeWithSimulatedData,
			c(list(.q606_sim, q = 0.5, lambda_selection = sel), extra)
		)

		expect_true(is.finite(f_1$att_hat))
		expect_true(is.finite(f_1L$att_hat))
		expect_true(is.finite(f_05$att_hat))
		expect_equal(f_1L$att_hat, f_1$att_hat)
		expect_identical(f_1L$internal$calc_ses, FALSE)
		expect_identical(f_1$internal$calc_ses, FALSE)

		b_1 <- do.call(
			betwfeWithSimulatedData,
			c(list(.q606_sim, q = 1, lambda_selection = sel), extra)
		)
		b_1L <- do.call(
			betwfeWithSimulatedData,
			c(list(.q606_sim, q = 1L, lambda_selection = sel), extra)
		)
		b_05 <- do.call(
			betwfeWithSimulatedData,
			c(list(.q606_sim, q = 0.5, lambda_selection = sel), extra)
		)

		expect_true(is.finite(b_1$att_hat))
		expect_true(is.finite(b_1L$att_hat))
		expect_true(is.finite(b_05$att_hat))
		expect_equal(b_1L$att_hat, b_1$att_hat)
		expect_identical(b_1L$calc_ses, FALSE)
		expect_identical(b_1$calc_ses, FALSE)
	}
})

test_that("checkFetwfeInputs collects q > 1 alongside other violations in one error (#606)", {
	err <- expect_error(.q606_call_door("fetwfe", q = 2, alpha = 2))
	msg <- conditionMessage(err)
	expect_match(msg, "q must be in (0, 1]", fixed = TRUE)
	expect_match(msg, "q > 1 is not currently supported", fixed = TRUE)
	expect_match(msg, "alpha must be in (0, 1)", fixed = TRUE)
})
