# Direct unit and wiring tests for the debiasedATT() split and shared
# high-dimensional helpers (#614).

.mk_panel_614 <- function(
	adopt = c(2L, 3L, 4L),
	d = 12L,
	N = 20L,
	T = 8L,
	seed = 3L
) {
	set.seed(seed)
	n_per_cohort <- if (length(adopt) == 3L && N == 24L) 6L else 4L
	cohort_of_unit <- c(
		rep(0L, N - length(adopt) * n_per_cohort),
		rep(adopt[1L], n_per_cohort),
		rep(adopt[2L], n_per_cohort),
		rep(adopt[3L], n_per_cohort)
	)
	eff <- stats::setNames(c(0.5, 1.75, 3.0), as.character(adopt))
	covs <- matrix(stats::rnorm(N * d), N, d)
	do.call(
		rbind,
		lapply(seq_len(N), function(i) {
			g <- cohort_of_unit[i]
			df <- data.frame(
				unit = sprintf("u%02d", i),
				year = seq_len(T),
				treat = as.integer(g > 0L & seq_len(T) >= g)
			)
			for (j in seq_len(d)) {
				df[[paste0("x", j)]] <- covs[i, j]
			}
			te <- if (g > 0L) eff[[as.character(g)]] else 0
			df$y <- 0.3 *
				seq_len(T) /
				T +
				te * df$treat +
				0.2 * covs[i, 1L] +
				stats::rnorm(T, 0, 0.4)
			df
		})
	)
}

.mk_fp_fixtures_614 <- function() {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 1.5,
		seed = 11
	)
	dat <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 11
	)
	dat$indep_counts <- NA
	list(
		cohort = fetwfeWithSimulatedData(
			dat,
			q = 0.5,
			fusion_structure = "cohort"
		),
		event_study = fetwfeWithSimulatedData(
			dat,
			q = 0.5,
			fusion_structure = "event_study"
		),
		nogls = fetwfe(
			pdata = dat$pdata,
			time_var = dat$time_var,
			unit_var = dat$unit_var,
			treatment = dat$treatment,
			response = dat$response,
			covs = dat$covs,
			q = 0.5,
			verbose = FALSE,
			gls = FALSE
		),
		q1_gls = fetwfeWithSimulatedData(dat, q = 1),
		ridge = fetwfeWithSimulatedData(dat, q = 0.5, add_ridge = TRUE)
	)
}

fp_614 <- .mk_fp_fixtures_614()

hd_614 <- fetwfe(
	pdata = .mk_panel_614(
		adopt = c(2L, 3L, 4L),
		d = 12L,
		N = 20L,
		T = 8L,
		seed = 3L
	),
	time_var = "year",
	unit_var = "unit",
	treatment = "treat",
	covs = paste0("x", 1:12),
	response = "y",
	q = 0.5,
	verbose = FALSE,
	sig_eps_sq = 0.16,
	sig_eps_c_sq = 0.1
)

hd_scattered_614 <- fetwfe(
	pdata = .mk_panel_614(
		adopt = c(2L, 4L, 7L),
		d = 10L,
		N = 24L,
		T = 8L,
		seed = 5L
	),
	time_var = "year",
	unit_var = "unit",
	treatment = "treat",
	covs = paste0("x", 1:10),
	response = "y",
	q = 0.5,
	verbose = FALSE,
	gls = FALSE
)

.hand_a_att_614 <- function(fit, A = NULL) {
	G <- fit$G
	T_ <- fit$T
	treat_inds <- fit$treat_inds
	num_treats <- length(treat_inds)
	p <- ncol(fit$internal$X_final)
	first_inds <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		fit,
		G = G,
		T = T_
	)$first_inds
	sizes <- diff(c(first_inds, num_treats + 1L))
	cohort_of_treat <- rep(seq_len(G), times = sizes)
	a_beta <- numeric(p)
	for (g in seq_len(G)) {
		idx <- treat_inds[cohort_of_treat == g]
		a_beta[idx] <- fit$cohort_probs[g] / length(idx)
	}
	if (is.null(A)) {
		A <- fetwfe:::genFullInvFusionTransformMat(
			first_inds = first_inds,
			T = T_,
			G = G,
			d = fit$d,
			num_treats = num_treats,
			fusion_structure = fit$fusion_structure,
			d_inv_treat = fit$internal$d_inv_treat
		)
	}
	list(
		first_inds = first_inds,
		A = A,
		a_beta = a_beta,
		a_att = as.numeric(crossprod(A, a_beta))
	)
}

hd_614_ref <- local({
	X <- hd_614$internal$X_final
	n <- nrow(X)
	T_ <- hd_614$T
	N <- n / T_
	Sig <- crossprod(X) / n
	hand <- .hand_a_att_614(hd_614)
	cv_ref <- fetwfe:::.cv_lambda_node(
		Sig,
		hand$a_att,
		X,
		N,
		T_,
		riesz_max_iter = 5000L,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	)
	list(
		X = X,
		y = as.numeric(hd_614$internal$y_final),
		n = n,
		p = ncol(X),
		T = T_,
		N = N,
		Sig = Sig,
		hand = hand,
		cv_ref = cv_ref
	)
})

test_that(".resolve_highdim_lambda_c() handles fixed and cv modes (#614)", {
	X <- hd_614_ref$X
	T_ <- hd_614_ref$T
	N <- hd_614_ref$N
	Sig <- hd_614_ref$Sig
	a_att <- hd_614_ref$hand$a_att

	# Fixed numeric lambda_c returns unchanged without calling .cv_lambda_node().
	res_fixed <- testthat::with_mocked_bindings(
		.cv_lambda_node = function(...) {
			stop("should not run CV for fixed lambda_c")
		},
		fetwfe:::.resolve_highdim_lambda_c(
			Sig = Sig,
			a_att = a_att,
			X = X,
			N = N,
			T = T_,
			lambda_c = 0.75,
			riesz_max_iter = 5000L,
			riesz_tol = 1e-9,
			cv_time_budget = Inf
		),
		.package = "fetwfe"
	)
	expect_identical(names(res_fixed), c("lambda_c_used", "lambda_cv"))
	expect_identical(res_fixed$lambda_c_used, 0.75)
	expect_null(res_fixed$lambda_cv)

	# lambda_c = "cv" forwards all arguments to .cv_lambda_node() and extracts lambda_c.
	seen <- NULL
	fake_cv <- list(
		lambda_c = 0.42,
		fallback = FALSE,
		fallback_reason = NA_character_,
		cv_loss = c(0.2, 0.1),
		feasible = c(TRUE, TRUE),
		bailed = c(FALSE, FALSE),
		mult_grid = c(0.42, 1.0)
	)
	res_mock <- testthat::with_mocked_bindings(
		.cv_lambda_node = function(
			Sig_full,
			a,
			X,
			N_units,
			T,
			riesz_max_iter,
			riesz_tol,
			cv_time_budget
		) {
			seen <<- list(
				Sig_dim = dim(Sig_full),
				a_len = length(a),
				X_dim = dim(X),
				N_units = N_units,
				T = T,
				riesz_max_iter = riesz_max_iter,
				riesz_tol = riesz_tol,
				cv_time_budget = cv_time_budget
			)
			fake_cv
		},
		fetwfe:::.resolve_highdim_lambda_c(
			Sig = Sig,
			a_att = a_att,
			X = X,
			N = N,
			T = T_,
			lambda_c = "cv",
			riesz_max_iter = 1234L,
			riesz_tol = 1e-7,
			cv_time_budget = 60
		),
		.package = "fetwfe"
	)
	expect_identical(seen$Sig_dim, dim(Sig))
	expect_identical(seen$a_len, length(a_att))
	expect_identical(seen$X_dim, dim(X))
	expect_identical(seen$N_units, N)
	expect_identical(seen$T, T_)
	expect_identical(seen$riesz_max_iter, 1234L)
	expect_identical(seen$riesz_tol, 1e-7)
	expect_identical(seen$cv_time_budget, 60)
	expect_identical(res_mock$lambda_c_used, 0.42)
	expect_identical(res_mock$lambda_cv, fake_cv)

	# Real CV call matches direct .cv_lambda_node().
	cv_ref <- hd_614_ref$cv_ref
	res_real <- fetwfe:::.resolve_highdim_lambda_c(
		Sig = Sig,
		a_att = a_att,
		X = X,
		N = N,
		T = T_,
		lambda_c = "cv",
		riesz_max_iter = 5000L,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	)
	expect_identical(res_real$lambda_c_used, cv_ref$lambda_c)
	expect_identical(res_real$lambda_cv$fallback, cv_ref$fallback)
	expect_identical(res_real$lambda_cv$mult_grid, cv_ref$mult_grid)
})

test_that(".attach_highdim_diagnostics() appends fields in canonical order and subsets lambda_cv (#614)", {
	base_out <- structure(list(att = 1.25, se = 0.4), class = "debiased_att")

	# Fixed mode without lambda_cv or cell_diag.
	fixed_out <- fetwfe:::.attach_highdim_diagnostics(
		out = base_out,
		feasibility = 0.01,
		converged = TRUE,
		lambda_node = 0.5,
		lambda_c = 1.0,
		lambda_c_used = 1.0
	)
	expect_identical(
		names(fixed_out),
		c(
			"att",
			"se",
			"feasibility",
			"converged",
			"lambda_node",
			"lambda_c",
			"lambda_c_selection"
		)
	)
	expect_identical(fixed_out$att, 1.25)
	expect_identical(fixed_out$feasibility, 0.01)
	expect_identical(fixed_out$converged, TRUE)
	expect_identical(fixed_out$lambda_node, 0.5)
	expect_identical(fixed_out$lambda_c, 1.0)
	expect_identical(fixed_out$lambda_c_selection, "fixed")
	expect_s3_class(fixed_out, "debiased_att")

	# CV mode with extra fields on lambda_cv (non-vacuous 6-key subsetting) and cell_diag.
	lambda_cv_full <- list(
		lambda_c = 0.3,
		extra_field = "drop_me",
		fallback = FALSE,
		fallback_reason = NA_character_,
		cv_loss = c(-0.2, -0.3),
		feasible = c(TRUE, TRUE),
		bailed = c(FALSE, FALSE),
		mult_grid = c(0.3, 1.0)
	)
	cell_diag <- list(
		feasibility = c(0.02, 0.03),
		converged = c(TRUE, FALSE),
		lambda_node = c(0.6, 0.7)
	)
	cv_out <- fetwfe:::.attach_highdim_diagnostics(
		out = base_out,
		feasibility = c(0.01, 0.015),
		converged = c(TRUE, TRUE),
		lambda_node = c(0.5, 0.55),
		lambda_c = "cv",
		lambda_c_used = 0.3,
		lambda_cv = lambda_cv_full,
		cell_diag = cell_diag
	)
	expect_identical(
		names(cv_out),
		c(
			"att",
			"se",
			"feasibility",
			"converged",
			"lambda_node",
			"lambda_c",
			"lambda_c_selection",
			"lambda_cv",
			"propensity_feasibility",
			"propensity_converged",
			"propensity_lambda_node"
		)
	)
	expect_identical(cv_out$lambda_c, 0.3)
	expect_identical(cv_out$lambda_c_selection, "cv")
	expect_identical(
		names(cv_out$lambda_cv),
		c(
			"cv_loss",
			"feasible",
			"mult_grid",
			"fallback",
			"fallback_reason",
			"bailed"
		)
	)
	expect_false("lambda_c" %in% names(cv_out$lambda_cv))
	expect_false("extra_field" %in% names(cv_out$lambda_cv))
	expect_identical(cv_out$lambda_cv$mult_grid, c(0.3, 1.0))
	expect_identical(cv_out$propensity_feasibility, cell_diag$feasibility)
	expect_identical(cv_out$propensity_converged, cell_diag$converged)
	expect_identical(cv_out$propensity_lambda_node, cell_diag$lambda_node)
})

test_that(".build_att_theta_direction() matches hand computation across fusion structures and reuses A (#614)", {
	for (nm in c("cohort", "event_study")) {
		fit <- fp_614[[nm]]
		ref <- .hand_a_att_614(fit)
		a_null <- fetwfe:::.build_att_theta_direction(
			fit,
			first_inds = ref$first_inds
		)
		expect_equal(a_null, ref$a_att, tolerance = 1e-12, info = nm)
		expect_equal(
			sum(c(0, a_null) * fit$internal$theta_hat),
			fit$att_hat,
			tolerance = 1e-10,
			info = nm
		)
	}

	# Scattered cohorts (non-consecutive adoption).
	ref_sc <- .hand_a_att_614(hd_scattered_614)
	a_sc <- fetwfe:::.build_att_theta_direction(
		hd_scattered_614,
		first_inds = ref_sc$first_inds
	)
	expect_equal(a_sc, ref_sc$a_att, tolerance = 1e-12)
	expect_equal(
		sum(c(0, a_sc) * hd_scattered_614$internal$theta_hat),
		hd_scattered_614$att_hat,
		tolerance = 1e-10
	)

	# Caller-supplied A is reused without invoking genFullInvFusionTransformMat().
	ref_hd <- .hand_a_att_614(hd_614)
	a_reused <- testthat::with_mocked_bindings(
		genFullInvFusionTransformMat = function(...) {
			stop("should not recompute A")
		},
		fetwfe:::.build_att_theta_direction(
			hd_614,
			first_inds = ref_hd$first_inds,
			p = ncol(hd_614$internal$X_final),
			A = ref_hd$A
		),
		.package = "fetwfe"
	)
	expect_equal(a_reused, ref_hd$a_att, tolerance = 1e-12)

	# Distinct scaled A checks that the caller-supplied matrix enters crossprod.
	A_sentinel <- 2.5 * ref_hd$A
	a_sentinel <- testthat::with_mocked_bindings(
		genFullInvFusionTransformMat = function(...) {
			stop("should not recompute A")
		},
		fetwfe:::.build_att_theta_direction(
			hd_614,
			first_inds = ref_hd$first_inds,
			p = ncol(hd_614$internal$X_final),
			A = A_sentinel
		),
		.package = "fetwfe"
	)
	expect_equal(a_sentinel, 2.5 * ref_hd$a_att, tolerance = 1e-12)

	# Explicit `p` works when `fit$p` is absent.
	fit_no_p <- fp_614$cohort
	fit_no_p$p <- NULL
	ref_fp <- .hand_a_att_614(fp_614$cohort)
	a_no_p <- fetwfe:::.build_att_theta_direction(
		fit_no_p,
		first_inds = ref_fp$first_inds,
		p = ncol(fit_no_p$internal$X_final)
	)
	expect_equal(a_no_p, ref_fp$a_att, tolerance = 1e-12)
})

test_that(".validate_debiased_att_inputs() returns expected context across regimes (#614)", {
	expected_names <- c(
		"alpha",
		"B",
		"riesz_max_iter",
		"X",
		"y",
		"theta_hat",
		"n",
		"p",
		"highdim",
		"G",
		"T",
		"var_weight"
	)

	# Fixed-p analytic: alpha defaults to fit$alpha; invalid B/seed ignored in analytic mode.
	ctx_fp <- fetwfe:::.validate_debiased_att_inputs(
		fit = fp_614$cohort,
		alpha = NULL,
		method = "analytic",
		B = -5,
		seed = "ignored",
		lambda_c = 1.0,
		riesz_max_iter = 2500,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	)
	expect_identical(names(ctx_fp), expected_names)
	expect_identical(ctx_fp$alpha, fp_614$cohort$alpha)
	expect_identical(ctx_fp$riesz_max_iter, 2500L)
	expect_identical(ctx_fp$highdim, FALSE)
	expect_identical(ctx_fp$n, nrow(fp_614$cohort$internal$X_final))
	expect_identical(ctx_fp$p, ncol(fp_614$cohort$internal$X_final))
	expect_identical(
		ctx_fp$var_weight,
		fp_614$cohort$internal$variance_components$att_var_2
	)
	expect_null(ctx_fp$B)

	ctx_lazy <- fetwfe:::.validate_debiased_att_inputs(
		fit = fp_614$cohort,
		alpha = NULL,
		method = "analytic",
		B = stop("must not evaluate B"),
		seed = stop("must not evaluate seed"),
		lambda_c = 1.0,
		riesz_max_iter = 2500L,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	)
	expect_identical(names(ctx_lazy), expected_names)
	expect_null(ctx_lazy$B)
	db_lazy <- debiasedATT(
		fp_614$cohort,
		method = "analytic",
		B = stop("must not evaluate B"),
		seed = stop("must not evaluate seed")
	)
	expect_s3_class(db_lazy, "debiased_att")
	expect_true(is.finite(db_lazy$att))

	# Fixed-p bootstrap coerces B to integer and respects explicit alpha.
	ctx_boot <- fetwfe:::.validate_debiased_att_inputs(
		fit = fp_614$cohort,
		alpha = 0.1,
		method = "bootstrap",
		B = 200,
		seed = 7L,
		lambda_c = 1.0,
		riesz_max_iter = 5000L,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	)
	expect_identical(ctx_boot$alpha, 0.1)
	expect_identical(ctx_boot$B, 200L)

	# Fixed-p gls = FALSE (calc_ses = FALSE, sig_eps_sq = NA) falls back to .plugin_v2().
	ctx_nogls <- fetwfe:::.validate_debiased_att_inputs(
		fit = fp_614$nogls,
		alpha = NULL,
		method = "analytic",
		B = 1000L,
		seed = NULL,
		lambda_c = 1.0,
		riesz_max_iter = 5000L,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	)
	expect_identical(ctx_nogls$highdim, FALSE)
	expect_equal(
		ctx_nogls$var_weight,
		fetwfe:::.plugin_v2(fp_614$nogls),
		tolerance = 1e-12
	)

	# High-dim gls = FALSE fit sets highdim = TRUE.
	ctx_hd <- fetwfe:::.validate_debiased_att_inputs(
		fit = hd_scattered_614,
		alpha = NULL,
		method = "analytic",
		B = 1000L,
		seed = NULL,
		lambda_c = "cv",
		riesz_max_iter = 5000L,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	)
	expect_identical(ctx_hd$highdim, TRUE)
})

test_that(".validate_debiased_att_inputs() enforces every error branch and precedence (#614)", {
	call_val <- function(
		fit = fp_614$cohort,
		alpha = NULL,
		method = "analytic",
		B = 1000L,
		seed = NULL,
		lambda_c = 1.0,
		riesz_max_iter = 5000L,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	) {
		fetwfe:::.validate_debiased_att_inputs(
			fit = fit,
			alpha = alpha,
			method = method,
			B = B,
			seed = seed,
			lambda_c = lambda_c,
			riesz_max_iter = riesz_max_iter,
			riesz_tol = riesz_tol,
			cv_time_budget = cv_time_budget
		)
	}

	# 1. Fit class check precedes alpha.
	expect_error(
		call_val(fit = structure(list(), class = "etwfe"), alpha = 2),
		"debiasedATT() requires a fitted object from fetwfe().",
		fixed = TRUE
	)
	# 2. Alpha check precedes bootstrap B/seed check.
	expect_error(
		call_val(alpha = 0, method = "bootstrap", B = -1),
		"debiasedATT(): `alpha`",
		fixed = TRUE
	)
	# 3. Bootstrap B/seed check precedes nodewise args.
	expect_error(
		call_val(method = "bootstrap", B = 0, lambda_c = -1),
		"debiasedATT(): `B`",
		fixed = TRUE
	)
	expect_error(
		call_val(method = "bootstrap", B = 100L, seed = 1.5, lambda_c = -1),
		"debiasedATT(): `seed`",
		fixed = TRUE
	)
	# 4. Nodewise arg checks precede fit-state checks (calc_ses / add_ridge).
	expect_error(
		call_val(fit = fp_614$q1_gls, lambda_c = "bad"),
		"debiasedATT(): `lambda_c`",
		fixed = TRUE
	)
	expect_error(
		call_val(fit = fp_614$q1_gls, riesz_max_iter = 0),
		"debiasedATT(): `riesz_max_iter`",
		fixed = TRUE
	)
	expect_error(
		call_val(fit = fp_614$q1_gls, riesz_tol = -1),
		"debiasedATT(): `riesz_tol`",
		fixed = TRUE
	)
	expect_error(
		call_val(fit = fp_614$q1_gls, cv_time_budget = 0),
		"debiasedATT(): `cv_time_budget`",
		fixed = TRUE
	)
	# 5. Fixed-p GLS calc_ses = FALSE check precedes add_ridge.
	bad_q1_ridge <- fp_614$q1_gls
	bad_q1_ridge$internal$y_final <- c(bad_q1_ridge$internal$y_final, 0)
	expect_error(
		call_val(fit = bad_q1_ridge),
		"debiasedATT() requires a fit computed with q < 1 (bridge selection) in the fixed-p (p < NT) regime",
		fixed = TRUE
	)
	# 6. add_ridge check precedes V2 and unbalanced-panel checks.
	bad_ridge_unbal <- fp_614$ridge
	bad_ridge_unbal$T <- 7L
	expect_error(
		call_val(fit = bad_ridge_unbal),
		"debiasedATT() does not support fits made with add_ridge = TRUE",
		fixed = TRUE
	)
	# 7. V2 plug-in fallback check precedes unbalanced-panel check.
	bad_v2_unbal <- fp_614$nogls
	bad_v2_unbal$catt_df <- NULL
	bad_v2_unbal$T <- 7L
	expect_error(
		call_val(fit = bad_v2_unbal),
		"debiasedATT(): could not compute the plug-in cohort-weight variance (V2)",
		fixed = TRUE
	)
	# 8. Unbalanced panel check.
	bad_unbal <- fp_614$cohort
	bad_unbal$T <- 7L
	expect_error(
		call_val(fit = bad_unbal),
		"expected a balanced panel",
		fixed = TRUE
	)
})

test_that(".debiased_att_highdim_direction() matches direct solvers and emits both warnings (#614)", {
	X <- hd_614_ref$X
	y <- hd_614_ref$y
	p <- hd_614_ref$p
	T_ <- hd_614_ref$T
	N <- hd_614_ref$N
	Sig <- hd_614_ref$Sig
	a_th <- hd_614_ref$hand$a_att

	# Fixed lambda_c = 1.0.
	hd_fixed <- fetwfe:::.debiased_att_highdim_direction(
		X = X,
		y = y,
		Sig = Sig,
		a_th = a_th,
		N_units = N,
		T = T_,
		p = p,
		lambda_c = 1.0,
		riesz_max_iter = 5000L,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	)
	nw_ref <- fetwfe:::.solve_nodewise(
		Sig,
		a_th,
		p = p,
		N = N,
		lambda_c = 1.0,
		max_iter = 5000L,
		tol = 1e-9
	)
	q1_ref <- fetwfe:::.fit_q1_nuisance(X, y, N, T_)
	expect_identical(
		names(hd_fixed),
		c(
			"v",
			"theta_nuis",
			"feasibility",
			"converged",
			"lambda_node",
			"lambda_c_used",
			"lambda_cv"
		)
	)
	expect_identical(hd_fixed$lambda_c_used, 1.0)
	expect_null(hd_fixed$lambda_cv)
	expect_identical(hd_fixed$converged, nw_ref$converged)
	expect_equal(
		as.numeric(hd_fixed$v),
		as.numeric(nw_ref$v),
		tolerance = 1e-12
	)
	expect_equal(hd_fixed$theta_nuis, q1_ref, tolerance = 1e-12)
	expect_equal(hd_fixed$feasibility, nw_ref$feasibility, tolerance = 1e-12)
	expect_equal(hd_fixed$lambda_node, nw_ref$lambda_node, tolerance = 1e-12)

	# CV lambda_c = "cv".
	hd_cv <- fetwfe:::.debiased_att_highdim_direction(
		X = X,
		y = y,
		Sig = Sig,
		a_th = a_th,
		N_units = N,
		T = T_,
		p = p,
		lambda_c = "cv",
		riesz_max_iter = 5000L,
		riesz_tol = 1e-9,
		cv_time_budget = Inf
	)
	cv_ref <- hd_614_ref$cv_ref
	nw_cv_ref <- fetwfe:::.solve_nodewise(
		Sig,
		a_th,
		p = p,
		N = N,
		lambda_c = cv_ref$lambda_c,
		max_iter = 5000L,
		tol = 1e-9
	)
	expect_identical(hd_cv$lambda_c_used, cv_ref$lambda_c)
	expect_false(is.null(hd_cv$lambda_cv))
	expect_identical(hd_cv$lambda_cv$fallback, cv_ref$fallback)
	expect_equal(
		as.numeric(hd_cv$v),
		as.numeric(nw_cv_ref$v),
		tolerance = 1e-12
	)
	expect_equal(hd_cv$lambda_node, nw_cv_ref$lambda_node, tolerance = 1e-12)

	# Warning path 1: infeasible direction (feasibility > lambda_node).
	expect_warning(
		res_infeas <- testthat::with_mocked_bindings(
			.solve_nodewise = function(...) {
				list(
					v = numeric(p),
					lambda_node = 0.25,
					feasibility = 0.8,
					converged = FALSE
				)
			},
			.fit_q1_nuisance = function(...) rep(0, p + 1L),
			fetwfe:::.debiased_att_highdim_direction(
				X = X,
				y = y,
				Sig = Sig,
				a_th = a_th,
				N_units = N,
				T = T_,
				p = p,
				lambda_c = 1.0,
				riesz_max_iter = 5000L,
				riesz_tol = 1e-9,
				cv_time_budget = Inf
			),
			.package = "fetwfe"
		),
		"did not meet its feasibility constraint (||Sig v - a||_inf = ",
		fixed = TRUE
	)
	expect_identical(res_infeas$converged, FALSE)
	expect_equal(res_infeas$feasibility, 0.8, tolerance = 1e-12)

	# Warning path 2: feasible but unconverged direction (!converged).
	expect_warning(
		res_unconv <- testthat::with_mocked_bindings(
			.solve_nodewise = function(...) {
				list(
					v = numeric(p),
					lambda_node = 0.25,
					feasibility = 0.2,
					converged = FALSE
				)
			},
			.fit_q1_nuisance = function(...) rep(0, p + 1L),
			fetwfe:::.debiased_att_highdim_direction(
				X = X,
				y = y,
				Sig = Sig,
				a_th = a_th,
				N_units = N,
				T = T_,
				p = p,
				lambda_c = 1.0,
				riesz_max_iter = 5000L,
				riesz_tol = 1e-9,
				cv_time_budget = Inf
			),
			.package = "fetwfe"
		),
		"hit `riesz_max_iter` (the feasibility constraint is met",
		fixed = TRUE
	)
	expect_identical(res_unconv$converged, FALSE)
	expect_equal(res_unconv$feasibility, 0.2, tolerance = 1e-12)
})

test_that("debiasedATT() wires fixed-p and high-dim paths through the new helpers (#614)", {
	orig_val <- fetwfe:::.validate_debiased_att_inputs
	orig_dir <- fetwfe:::.build_att_theta_direction
	orig_hd <- fetwfe:::.debiased_att_highdim_direction
	orig_res <- fetwfe:::.resolve_highdim_lambda_c
	orig_att <- fetwfe:::.attach_highdim_diagnostics

	# Fixed-p: calls validator + direction only; high-dim helpers stay uncalled.
	calls_fp <- character(0)
	db_fp_ref <- debiasedATT(fp_614$cohort)
	db_fp <- testthat::with_mocked_bindings(
		.validate_debiased_att_inputs = function(...) {
			calls_fp <<- c(calls_fp, "validate")
			orig_val(...)
		},
		.build_att_theta_direction = function(...) {
			calls_fp <<- c(calls_fp, "direction")
			orig_dir(...)
		},
		.debiased_att_highdim_direction = function(...) {
			stop("highdim helper should not run on fixed-p")
		},
		.resolve_highdim_lambda_c = function(...) {
			stop("resolve_highdim_lambda_c should not run on fixed-p")
		},
		.attach_highdim_diagnostics = function(...) {
			stop("attach_highdim_diagnostics should not run on fixed-p")
		},
		debiasedATT(fp_614$cohort),
		.package = "fetwfe"
	)
	expect_identical(calls_fp, c("validate", "direction"))
	expect_equal(db_fp$att, db_fp_ref$att, tolerance = 1e-12)
	expect_equal(db_fp$se, db_fp_ref$se, tolerance = 1e-12)

	# High-dim: routes through all five helpers and carries helper outputs.
	calls_hd <- character(0)
	db_hd_ref <- debiasedATT(hd_614, lambda_c = hd_614_ref$cv_ref$lambda_c)
	db_hd <- testthat::with_mocked_bindings(
		.validate_debiased_att_inputs = function(...) {
			calls_hd <<- c(calls_hd, "validate")
			orig_val(...)
		},
		.build_att_theta_direction = function(...) {
			calls_hd <<- c(calls_hd, "direction")
			orig_dir(...)
		},
		.debiased_att_highdim_direction = function(...) {
			calls_hd <<- c(calls_hd, "hd_dir")
			orig_hd(...)
		},
		.resolve_highdim_lambda_c = function(...) {
			calls_hd <<- c(calls_hd, "resolve_lc")
			orig_res(...)
		},
		.attach_highdim_diagnostics = function(...) {
			calls_hd <<- c(calls_hd, "attach_diag")
			out <- orig_att(...)
			out$wired_sentinel <- TRUE
			out
		},
		debiasedATT(hd_614, lambda_c = "cv"),
		.package = "fetwfe"
	)
	expect_identical(
		calls_hd,
		c("validate", "direction", "hd_dir", "resolve_lc", "attach_diag")
	)
	expect_true(isTRUE(db_hd$wired_sentinel))
	expect_identical(db_hd$lambda_c, hd_614_ref$cv_ref$lambda_c)
	expect_equal(db_hd$att, db_hd_ref$att, tolerance = 1e-12)
	expect_equal(db_hd$se, db_hd_ref$se, tolerance = 1e-12)
})

test_that("high-dim simultaneousCIs(method = 'bootstrap') wires through all three shared helpers (#614)", {
	orig_dir <- fetwfe:::.build_att_theta_direction
	orig_res <- fetwfe:::.resolve_highdim_lambda_c
	orig_att <- fetwfe:::.attach_highdim_diagnostics

	calls <- character(0)
	passed_A_non_null <- FALSE

	sc_ref <- simultaneousCIs(
		hd_614,
		family = "cohort",
		method = "bootstrap",
		B = 100L,
		seed = 1L,
		lambda_c = hd_614_ref$cv_ref$lambda_c
	)
	sc <- testthat::with_mocked_bindings(
		.build_att_theta_direction = function(
			fit,
			first_inds,
			p = fit$p,
			A = NULL
		) {
			calls <<- c(calls, "direction")
			passed_A_non_null <<- !is.null(A)
			orig_dir(fit, first_inds = first_inds, p = p, A = A)
		},
		.resolve_highdim_lambda_c = function(...) {
			calls <<- c(calls, "resolve_lc")
			orig_res(...)
		},
		.attach_highdim_diagnostics = function(...) {
			calls <<- c(calls, "attach_diag")
			out <- orig_att(...)
			out$wired_sentinel <- TRUE
			out
		},
		simultaneousCIs(
			hd_614,
			family = "cohort",
			method = "bootstrap",
			B = 100L,
			seed = 1L,
			lambda_c = "cv"
		),
		.package = "fetwfe"
	)
	expect_identical(calls, c("direction", "resolve_lc", "attach_diag"))
	expect_true(passed_A_non_null)
	expect_true(isTRUE(sc$wired_sentinel))
	expect_identical(sc$lambda_c, sc_ref$lambda_c)
	expect_equal(sc$ci$estimate, sc_ref$ci$estimate, tolerance = 1e-12)
	expect_equal(sc$lambda_node, sc_ref$lambda_node, tolerance = 1e-12)
})
