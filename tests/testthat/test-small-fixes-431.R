# Keep `fixed = TRUE` on `expect_error()` / `grepl()` anchors in this file:
# `stopifnot()` deparses contain parentheses and dots that act as regex syntax.

# Cross-door message identity + six distinct messages prevent `expect_null()`
# from passing on an earlier call-less error before `.validate_gen_coefs_scalars()`.
test_that("genCoefs()/genCoefsCore() scalar errors carry no call (#431 item 1)", {
	grab <- function(expr) tryCatch(expr, error = function(e) e)

	cases <- list(
		T_bad = list(G = 3, T = 1, d = 2, density = 0.5, eff_size = 1),
		G_bad = list(G = 0, T = 5, d = 2, density = 0.5, eff_size = 1),
		G_gt_T_minus_1 = list(G = 5, T = 5, d = 2, density = 0.5, eff_size = 1),
		d_bad = list(G = 3, T = 5, d = -1, density = 0.5, eff_size = 1),
		density_bad = list(G = 3, T = 5, d = 2, density = 0, eff_size = 1),
		eff_size_bad = list(G = 3, T = 5, d = 2, density = 0.5, eff_size = "a")
	)

	msgs <- character(0)
	for (nm in names(cases)) {
		e_gc <- grab(do.call(genCoefs, cases[[nm]]))
		e_core <- grab(do.call(genCoefsCore, cases[[nm]]))

		expect_s3_class(e_gc, "error")
		expect_s3_class(e_core, "error")

		expect_null(conditionCall(e_gc), info = nm)
		expect_null(conditionCall(e_core), info = nm)

		expect_identical(
			conditionMessage(e_gc),
			conditionMessage(e_core),
			info = nm
		)

		msgs <- c(msgs, conditionMessage(e_gc))
	}

	expect_length(msgs, 6L)
	expect_length(unique(msgs), 6L)
})

# Check deparse size and `is.name()` before `as.character()` (which errors on a
# closure), and trip a `stopifnot()` in each target's own frame rather than a
# deeper `%*%` frame. The 2000-char bound also catches `do.call("name", args)`,
# which names the function but still inlines every argument value.
test_that(".compute_att_pair() names the te function and stays small (#431 item 2)", {
	G <- 3L
	num_treats <- 6L
	# Large enough that a do.call()-inlined copy dwarfs the 2000-char bound.
	big_gram_inv <- matrix(0, nrow = 258L, ncol = 258L)

	# Trip getTeResultsOLS()'s own `stopifnot(nrow(psi_mat) == length(tes))`
	# while keeping `cohort_tes %*% cohort_probs` conformable above it.
	ols_args <- list(
		sig_eps_sq = 1,
		N = 10L,
		T = 4L,
		G = G,
		num_treats = num_treats,
		cohort_tes = rep(0.1, G),
		psi_mat = matrix(0, nrow = 2L, ncol = G),
		gram_inv = big_gram_inv,
		tes = rep(0, 3),
		calc_ses = TRUE
	)
	e_ols <- tryCatch(
		fetwfe:::.compute_att_pair(
			te_fn_name = "getTeResultsOLS",
			base_args = ols_args,
			in_sample_probs = list(
				cohort_probs = rep(1 / 3, G),
				cohort_probs_overall = rep(0.1, G)
			),
			indep_probs_args = list(),
			indep_count_data_available = FALSE
		),
		error = function(e) e
	)
	expect_s3_class(e_ols, "error")
	cl_ols <- conditionCall(e_ols)
	expect_lt(nchar(paste(deparse(cl_ols), collapse = "")), 2000)
	expect_true(is.name(cl_ols[[1]]))
	expect_identical(as.character(cl_ols[[1]]), "getTeResultsOLS")

	# Trip getTeResults2()'s own `stopifnot(all(!is.na(cohort_probs)))` before
	# `%*%` or `.compute_att_var1()`.
	bridge_args <- list(
		sig_eps_sq = 1,
		N = 10L,
		T = 4L,
		G = 1L,
		num_treats = num_treats,
		cohort_tes = 0.1,
		psi_mat = matrix(0, nrow = 1L, ncol = 1L),
		gram_inv = big_gram_inv,
		sel_treat_inds_shifted = 1L,
		d_inv_treat_sel = matrix(0, nrow = 1L, ncol = 1L),
		first_inds = 1L,
		theta_hat_treat_sel = 0,
		calc_ses = TRUE
	)
	e_bridge <- tryCatch(
		fetwfe:::.compute_att_pair(
			te_fn_name = "getTeResults2",
			base_args = bridge_args,
			in_sample_probs = list(
				cohort_probs = NA_real_,
				cohort_probs_overall = 0.1
			),
			indep_probs_args = list(),
			indep_count_data_available = FALSE
		),
		error = function(e) e
	)
	expect_s3_class(e_bridge, "error")
	cl_bridge <- conditionCall(e_bridge)
	expect_lt(nchar(paste(deparse(cl_bridge), collapse = "")), 2000)
	expect_true(is.name(cl_bridge[[1]]))
	expect_identical(as.character(cl_bridge[[1]]), "getTeResults2")

	# Independent .call_te() site: calc_ses = FALSE lets the in-sample call
	# succeed cheaply so the independent call hits the NA cohort_probs guard.
	indep_args <- bridge_args
	indep_args$calc_ses <- FALSE
	e_indep <- tryCatch(
		fetwfe:::.compute_att_pair(
			te_fn_name = "getTeResults2",
			base_args = indep_args,
			in_sample_probs = list(
				cohort_probs = 1,
				cohort_probs_overall = 0.1
			),
			indep_probs_args = list(
				cohort_probs = NA_real_,
				cohort_probs_overall = 0.1
			),
			indep_count_data_available = TRUE
		),
		error = function(e) e
	)
	expect_s3_class(e_indep, "error")
	cl_indep <- conditionCall(e_indep)
	expect_lt(nchar(paste(deparse(cl_indep), collapse = "")), 2000)
	expect_true(is.name(cl_indep[[1]]))
	expect_identical(as.character(cl_indep[[1]]), "getTeResults2")
})

# Keep `nt > 0` so `getP()`'s `num_treats` terms are exercised; avoid binding
# `T` (kept unbound for `base::T` in the next block).
test_that(".base_cols() folds are algebraically identical to the inline forms (#431 item 3)", {
	grid <- expand.grid(
		d_v = 0:8,
		g_v = 1:19,
		t_v = 2:20,
		KEEP.OUT.ATTRS = FALSE
	)
	grid <- grid[grid$g_v <= grid$t_v - 1L, ]
	expect_identical(nrow(grid), 1710L)

	# `.base_cols()` and `getP()` require scalar arguments, so evaluate via mapply.
	nt <- mapply(fetwfe:::getNumTreats, grid$g_v, grid$t_v)
	expect_true(all(nt > 0))

	whiff <- function(actual, oracle) {
		i <- which(actual != oracle)
		if (!length(i)) {
			return("no mismatch")
		}
		paste0(
			length(i),
			" cell(s) differ; first at G=",
			grid$g_v[i[1]],
			" T=",
			grid$t_v[i[1]],
			" d=",
			grid$d_v[i[1]],
			": actual=",
			actual[i[1]],
			" oracle=",
			oracle[i[1]]
		)
	}

	# Longhand oracles avoid calling `.base_cols()`.
	oracle_p <- grid$g_v +
		(grid$t_v - 1) +
		grid$d_v +
		grid$d_v * grid$g_v +
		grid$d_v * (grid$t_v - 1) +
		nt +
		nt * grid$d_v
	actual_p <- mapply(fetwfe:::getP, grid$g_v, grid$t_v, grid$d_v, nt)
	expect_identical(actual_p, oracle_p, info = whiff(actual_p, oracle_p))

	oracle_slice <- grid$g_v +
		grid$t_v -
		1 +
		grid$d_v * (1 + grid$g_v + grid$t_v - 1) +
		nt
	actual_slice <- mapply(
		fetwfe:::.base_cols,
		grid$g_v,
		grid$t_v,
		grid$d_v
	) +
		nt
	expect_identical(
		actual_slice,
		oracle_slice,
		info = whiff(actual_slice, oracle_slice)
	)
})

# Keep `T` unbound in this block so it resolves to `base::T` (`TRUE`).
test_that(".base_cols()/getNumTreats() reject bad arguments (#431 item 4)", {
	expect_error(
		fetwfe:::.base_cols(3, T, 2),
		"is.numeric(T) is not TRUE",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.base_cols(3, 5, NULL),
		"is.numeric(d) is not TRUE",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.base_cols(c(2, 3), 5, 2),
		"length(G) == 1L is not TRUE",
		fixed = TRUE
	)

	expect_error(
		fetwfe:::getNumTreats(3, T),
		"is.numeric(T) is not TRUE",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::getNumTreats(NULL, 5),
		"is.numeric(G) is not TRUE",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::getNumTreats(c(2, 3), 5),
		"length(G) == 1L is not TRUE",
		fixed = TRUE
	)

	# Integer inputs pass (`.base_cols()` returns double; `getNumTreats()` integer).
	expect_identical(fetwfe:::.base_cols(3L, 6L, 2L), 26)
	expect_identical(fetwfe:::getNumTreats(3L, 6L), 12L)
})

# Mocks are required to reach `.cv_grpreg_at_min()`'s fallback because
# `cv.grpreg()` indexes `lambda.min` directly from its strictly monotone grid.
test_that(".cv_grpreg_at_min() rejects a lambda.min absent from the grid (#431 item 5)", {
	mk <- function(grid, lmin) {
		list(lambda.min = lmin, fit = list(lambda = grid))
	}

	expect_error(
		fetwfe:::.cv_grpreg_at_min(mk(c(0.1, 0.25, 0.5, 1), 99)),
		"isTRUE(all.equal(cv_fit$fit$lambda[lam_idx], lambda_star)) is not TRUE",
		fixed = TRUE
	)

	# Duplicated grid value hits the fallback and takes the first match.
	expect_identical(
		fetwfe:::.cv_grpreg_at_min(mk(c(0.1, 0.5, 0.5, 1), 0.5)),
		2L
	)

	expect_identical(
		fetwfe:::.cv_grpreg_at_min(mk(c(0.1, 0.25, 0.5, 1), 0.5)),
		3L
	)
})

# Keep `N`, `T`, and `p` local to this block so the `base::T` test above stays
# unbound.
test_that(".check_c6_dims() reads slots with [[ not $ (#431 item 6, #614)", {
	N <- 4L
	T <- 3L
	p <- 5L
	base <- list(
		beta_hat = rnorm(p),
		p = p,
		N = N,
		T = T,
		internal = list(
			y = rnorm(N * T),
			X_ints = matrix(0, N * T, p),
			calc_ses = TRUE
		)
	)

	expect_silent(fetwfe:::.check_c6_dims(base, "etwfe"))

	top_cases <- list(
		beta_hat = list(
			sib = "beta_hat_raw",
			anchor = "C6 length(beta_hat) == p"
		),
		p = list(
			sib = "p_full",
			anchor = "C6 length(beta_hat) == p"
		),
		N = list(
			sib = "N_full",
			anchor = "C6 length(internal$y) == N * T"
		),
		T = list(
			sib = "T_full",
			anchor = "C6 length(internal$y) == N * T"
		),
		internal = list(
			sib = "internal_full",
			anchor = "C6 length(internal$y) == N * T"
		)
	)
	for (s in names(top_cases)) {
		fx <- base
		v <- fx[[s]]
		fx[[s]] <- NULL
		fx[[top_cases[[s]]$sib]] <- v
		expect_error(
			fetwfe:::.check_c6_dims(fx, "etwfe"),
			top_cases[[s]]$anchor,
			fixed = TRUE,
			info = s
		)
	}

	int_cases <- list(
		y = list(
			sib = "y_mean",
			anchor = "C6 length(internal$y) == N * T"
		),
		X_ints = list(
			sib = "X_ints_full",
			anchor = "C6 nrow(internal$X_ints) == N * T"
		),
		calc_ses = list(
			sib = "calc_ses_flag",
			anchor = "C8 calc_ses is length-1 logical"
		)
	)
	for (s in names(int_cases)) {
		fx <- base
		v <- fx$internal[[s]]
		fx$internal[[s]] <- NULL
		fx$internal[[int_cases[[s]]$sib]] <- v
		expect_error(
			fetwfe:::.check_c6_dims(fx, "etwfe"),
			int_cases[[s]]$anchor,
			fixed = TRUE,
			info = paste0("internal$", s)
		)
	}
})

test_that(".check_internal_slot_parity() uses exact [[ matching and scalar error detail (#614)", {
	mat <- matrix(seq_len(6), nrow = 3L, ncol = 2L)
	base <- list(
		calc_ses = TRUE,
		X_ints = mat,
		internal = list(
			calc_ses = TRUE,
			X_ints = mat
		)
	)

	expect_silent(
		fetwfe:::.check_internal_slot_parity(
			base,
			c("calc_ses", "X_ints"),
			"etwfe"
		)
	)

	fx_int <- base
	fx_int$internal_full <- fx_int$internal
	fx_int$internal <- NULL
	expect_error(
		fetwfe:::.check_internal_slot_parity(fx_int, "calc_ses", "etwfe"),
		"C11 calc_ses == internal$calc_ses",
		fixed = TRUE
	)

	fx_top <- base
	fx_top$calc_ses_flag <- fx_top$calc_ses
	fx_top$calc_ses <- NULL
	expect_error(
		fetwfe:::.check_internal_slot_parity(fx_top, "calc_ses", "etwfe"),
		"C11 calc_ses == internal$calc_ses",
		fixed = TRUE
	)

	fx_nested <- base
	fx_nested$internal$calc_ses_flag <- fx_nested$internal$calc_ses
	fx_nested$internal$calc_ses <- NULL
	expect_error(
		fetwfe:::.check_internal_slot_parity(fx_nested, "calc_ses", "etwfe"),
		"C11 calc_ses == internal$calc_ses",
		fixed = TRUE
	)

	# Matrix mismatch emits fixed scalar detail without formatting matrix entries.
	fx_mat <- base
	fx_mat$X_ints[1, 1] <- 987654
	err <- expect_error(
		fetwfe:::.check_internal_slot_parity(fx_mat, "X_ints", "etwfe"),
		"C11 X_ints == internal$X_ints",
		fixed = TRUE
	)
	expect_match(
		conditionMessage(err),
		"top-level `X_ints` differs from `internal$X_ints`.",
		fixed = TRUE
	)
	expect_false(grepl("987654", conditionMessage(err), fixed = TRUE))

	# Strict identical() comparison rejects drift all.equal() would tolerate.
	fx_tol <- base
	fx_tol$y_final <- c(1, 2, 3) * (1 + 1e-12)
	fx_tol$internal$y_final <- c(1, 2, 3)
	expect_error(
		fetwfe:::.check_internal_slot_parity(fx_tol, "y_final", "etwfe"),
		"C11 y_final == internal$y_final",
		fixed = TRUE
	)
})

# A well-conditioned Gram is load-bearing: on a singular Gram, `stop(NULL)`
# still errors even if the entry guard is removed.
test_that(".recompute_gram_and_sandwich() guards stop_message at entry (#431 item 7)", {
	N <- 4L
	T <- 2L
	n <- N * T
	x1 <- as.double(seq_len(n))
	X_ok <- cbind(x1, x1^2, rep(c(1, 0), n / 2))

	call_it <- function(sm) {
		fetwfe:::.recompute_gram_and_sandwich(
			X_final = X_ok,
			y_final = as.double(seq_len(n)),
			N = N,
			T = T,
			treat_inds = c(1L, 2L),
			num_treats = 2L,
			sel_feat_inds = c(1L, 2L, 3L),
			sel_treat_inds_shifted = c(1L, 2L),
			se_type = "default",
			on_singular = "stop",
			stop_message = sm
		)
	}

	expect_error(
		call_it(NULL),
		"is.character(stop_message) is not TRUE",
		fixed = TRUE
	)
	expect_error(call_it(""), "nzchar(stop_message) is not TRUE", fixed = TRUE)
	expect_error(
		call_it(NA_character_),
		"!is.na(stop_message) is not TRUE",
		fixed = TRUE
	)
	expect_error(
		call_it(c("a", "b")),
		"length(stop_message) == 1L is not TRUE",
		fixed = TRUE
	)

	ok <- call_it("a real message")
	expect_true(isTRUE(ok$calc_ses))
})

# Only the `grepl(..., fixed = TRUE)` assertions pin the wording; the
# `expect_identical()` check guards against a diverged inline literal.
test_that("the singular-Gram no-SE message is single-sourced (#431 item 8)", {
	msg <- fetwfe:::.SINGULAR_GRAM_NO_SE_MSG

	expect_true(grepl("not invertible", msg, fixed = TRUE))
	expect_true(grepl(
		"Standard errors will not be calculated",
		msg,
		fixed = TRUE
	))

	N <- 4L
	T <- 2L
	n <- N * T
	x1 <- as.double(seq_len(n))
	X_sing <- cbind(x1, x1, rep(c(1, 0), n / 2))
	w <- tryCatch(
		fetwfe:::getGramInv(
			N = N,
			T = T,
			X_final = X_sing,
			treat_inds = c(1L, 2L),
			num_treats = 2L,
			calc_ses = TRUE,
			sel_feat_inds = c(1L, 2L, 3L),
			sel_treat_inds_shifted = c(1L, 2L)
		),
		warning = function(w) w
	)
	expect_s3_class(w, "warning")
	expect_identical(conditionMessage(w), msg)
})
