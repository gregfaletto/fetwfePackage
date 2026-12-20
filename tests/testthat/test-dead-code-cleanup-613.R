# Internal cleanup invariants for #613 and #612 (getPsiGFused empty-support
# guard, removed vestigial internal helpers/formals, and preserved
# eventStudy() theta_hat NULL check).

test_that("getPsiGFused() rejects empty selected treatment indices on both row branches", {
	d_inv <- matrix(
		c(
			1,
			2,
			3,
			4,
			5,
			6,
			7,
			8,
			9,
			10,
			11,
			12
		),
		nrow = 4L,
		ncol = 3L,
		byrow = TRUE
	)

	expect_error(
		fetwfe:::getPsiGFused(1L, 2L, integer(0), d_inv),
		"length(sel_treat_inds_shifted) >= 1 is not TRUE",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::getPsiGFused(2L, 2L, integer(0), d_inv),
		"length(sel_treat_inds_shifted) >= 1 is not TRUE",
		fixed = TRUE
	)

	res_1col <- fetwfe:::getPsiGFused(1L, 3L, 2L, d_inv)
	expect_equal(res_1col$psi_g, 5)
	expect_true(is.matrix(res_1col$d_inv_treat_sel))
	expect_identical(dim(res_1col$d_inv_treat_sel), c(3L, 1L))
	expect_equal(
		res_1col$d_inv_treat_sel,
		matrix(c(2, 5, 8), nrow = 3L, ncol = 1L)
	)

	res_mcol <- fetwfe:::getPsiGFused(2L, 4L, c(1L, 3L), d_inv)
	expect_equal(res_mcol$psi_g, c(7, 9))
	expect_true(is.matrix(res_mcol$d_inv_treat_sel))
	expect_identical(dim(res_mcol$d_inv_treat_sel), c(3L, 2L))
	expect_equal(
		res_mcol$d_inv_treat_sel,
		matrix(c(4, 7, 10, 6, 9, 12), nrow = 3L, ncol = 2L)
	)

	res_1row_mcol <- fetwfe:::getPsiGFused(3L, 3L, c(1L, 3L), d_inv)
	expect_equal(res_1row_mcol$psi_g, c(7, 9))
	expect_true(is.matrix(res_1row_mcol$d_inv_treat_sel))
	expect_identical(dim(res_1row_mcol$d_inv_treat_sel), c(1L, 2L))
	expect_equal(
		res_1row_mcol$d_inv_treat_sel,
		matrix(c(7, 9), nrow = 1L, ncol = 2L)
	)

	res_1row_1col <- fetwfe:::getPsiGFused(3L, 3L, 2L, d_inv)
	expect_equal(res_1row_1col$psi_g, 8)
	expect_true(is.matrix(res_1row_1col$d_inv_treat_sel))
	expect_identical(dim(res_1row_1col$d_inv_treat_sel), c(1L, 1L))
	expect_equal(
		res_1row_1col$d_inv_treat_sel,
		matrix(8, nrow = 1L, ncol = 1L)
	)
})

test_that("removed vestigial helpers and has_alpha formal are absent from namespace", {
	ns <- asNamespace("fetwfe")
	expect_false(exists(".maxt_adjusted_p_nd", envir = ns, inherits = FALSE))
	expect_false(exists(".alpha_of", envir = ns, inherits = FALSE))
	expect_false("has_alpha" %in% names(formals(fetwfe:::.check_type_sanity)))
})

test_that("eventStudy() still guards NULL theta_hat on fetwfe fits", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		density = 0.5,
		eff_size = 1,
		d = 2,
		seed = 1
	)
	sim <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	fit <- fetwfeWithSimulatedData(sim, verbose = FALSE)
	fit$internal["theta_hat"] <- list(NULL)

	err <- tryCatch(eventStudy(fit), error = identity)
	expect_s3_class(err, "error")
	expect_match(msg_of(err), "theta_hat missing from x$internal", fixed = TRUE)
	expect_null(call_of(err))
})
