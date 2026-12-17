# Direct unit tests and dispatch-wiring checks for the bootstrap path's helpers
# (#614): `.simultaneous_cis_bootstrap_dispatch()`, the four lists that it and
# `.simultaneous_cis_impl()` hand to `.simultaneous_cis_bootstrap()`, and the
# worker's phase helpers. Every fit passes its variances, so no block needs
# lme4. The blocks that fit a high-dimensional (p >= NT) panel call
# skip_on_cran() for runtime, as the high-dimensional bootstrap suite does
# (#495).

.bss_fields <- list(
	boot_opts = c(
		"alpha",
		"B",
		"seed",
		"multiplier",
		"lambda_c",
		"riesz_max_iter",
		"riesz_tol",
		"cv_time_budget"
	),
	fit_ctx = c(
		"X_final",
		"y_final",
		"N",
		"T",
		"G",
		"treat_inds",
		"sel_feat_inds",
		"sel_treat_inds_shifted",
		"theta_sel",
		"cohort_probs_overall",
		"var_ref"
	),
	family_spec = c(
		"family",
		"K",
		"Psi",
		"estimates",
		"effect_labels",
		"pointwise_crit",
		"bonferroni_crit",
		"w2",
		"J_list"
	),
	highdim_spec = c("targets", "a_att", "cell_targets", "j_cells")
)
.bss_reg_fields <- c(
	"F_mat",
	"estimates_used",
	"A_db",
	"cell_diag",
	"lambda_c_used",
	"lambda_cv"
)
.bss_ci_cols <- c(
	"estimate",
	"simultaneous_ci_low",
	"simultaneous_ci_high",
	"pointwise_ci_low",
	"pointwise_ci_high"
)

# Fixed-p (p < NT) fixtures. The fetwfe fit's bridge leaves some treatment
# cells unselected, which D2 checks.
.bss_fp_sim <- local({
	coefs <- genCoefs(
		G = 3,
		T = 5,
		density = 0.5,
		eff_size = 1,
		d = 2,
		seed = 1
	)
	simulateData(coefs, N = 60, sig_eps_sq = 0.5, sig_eps_c_sq = 0.5, seed = 1)
})
.bss_fp_fit <- fetwfeWithSimulatedData(.bss_fp_sim)
.bss_fp_etwfe <- etwfeWithSimulatedData(.bss_fp_sim)

# High-dimensional (p >= NT) fixtures, built on first use: seed 1 is
# `.make_highdim_sim_fit()`'s recipe in test-simultaneous-bootstrap-highdim-142.R,
# and seed 6 that file's #304 recipe, whose bridge zeroes every treatment cell.
.bss_hd_cache <- new.env(parent = emptyenv())
.bss_hd_fit <- function(seed, add_ridge = FALSE) {
	key <- paste0("seed", seed, if (add_ridge) "_ridge" else "")
	if (is.null(.bss_hd_cache[[key]])) {
		coefs <- genCoefs(
			G = 3,
			T = 5,
			d = 22,
			density = 0.5,
			eff_size = 2,
			seed = seed
		)
		dat <- simulateData(
			coefs,
			N = 40,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = seed
		)
		.bss_hd_cache[[key]] <- fetwfe(
			pdata = dat$pdata,
			time_var = dat$time_var,
			unit_var = dat$unit_var,
			treatment = dat$treatment,
			response = dat$response,
			covs = dat$covs,
			q = 0.5,
			verbose = FALSE,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			add_ridge = add_ridge
		)
	}
	.bss_hd_cache[[key]]
}

# Evaluates `expr` with `.simultaneous_cis_bootstrap()` wrapped to record the
# four lists it receives before calling the real worker.
.bss_record_worker <- function(expr) {
	real_worker <- fetwfe:::.simultaneous_cis_bootstrap
	rec <- new.env(parent = emptyenv())
	result <- testthat::with_mocked_bindings(
		expr,
		.simultaneous_cis_bootstrap = function(
			boot_opts,
			fit_ctx,
			family_spec,
			highdim_spec
		) {
			rec$boot_opts <- boot_opts
			rec$fit_ctx <- fit_ctx
			rec$family_spec <- family_spec
			rec$highdim_spec <- highdim_spec
			real_worker(
				boot_opts = boot_opts,
				fit_ctx = fit_ctx,
				family_spec = family_spec,
				highdim_spec = highdim_spec
			)
		},
		.package = "fetwfe"
	)
	list(
		result = result,
		boot_opts = rec$boot_opts,
		fit_ctx = rec$fit_ctx,
		family_spec = rec$family_spec,
		highdim_spec = rec$highdim_spec
	)
}

# The high-dimensional directions rebuilt from the fit's slots with the
# builders the dispatch helper calls.
.bss_hd_reference <- function(fit, family) {
	G <- fit$G
	T_ <- fit$T
	p <- fit$p
	treat_inds <- fit$treat_inds
	num_treats <- length(treat_inds)
	offs <- fetwfe:::.resolve_cohort_offsets_and_first_inds(fit, G = G, T = T_)
	psi_tes_mat <- fetwfe:::.build_psi_tes_for_family(
		family = family,
		contrasts = NULL,
		G = G,
		T = T_,
		num_treats = num_treats,
		cohort_offsets_int = offs$cohort_offsets_int,
		first_inds = offs$first_inds,
		cohort_probs_overall = fit$cohort_probs_overall
	)
	A <- fetwfe:::genFullInvFusionTransformMat(
		first_inds = offs$first_inds,
		T = T_,
		G = G,
		d = fit$d,
		num_treats = num_treats,
		fusion_structure = fit$fusion_structure,
		d_inv_treat = fit$internal$d_inv_treat
	)
	a_beta_mat <- matrix(0, p, nrow(psi_tes_mat))
	a_beta_mat[treat_inds, ] <- t(psi_tes_mat)
	a_beta_att <- fetwfe:::.build_att_beta_direction(
		first_inds = offs$first_inds,
		num_treats = num_treats,
		G = G,
		p = p,
		treat_inds = treat_inds,
		cohort_probs = fit$cohort_probs
	)
	E_cells <- matrix(0, p, num_treats)
	E_cells[cbind(treat_inds, seq_len(num_treats))] <- 1
	list(
		targets = crossprod(A, a_beta_mat),
		a_att = as.numeric(crossprod(A, a_beta_att)),
		cell_targets = crossprod(A, E_cells),
		j_cells = fetwfe:::.build_j_list_for_family(
			family = family,
			K = nrow(psi_tes_mat),
			G = G,
			T = T_,
			cohort_offsets_int = offs$cohort_offsets_int,
			first_inds = offs$first_inds,
			cohort_probs_overall = fit$cohort_probs_overall,
			d_inv_treat_sel = diag(num_treats)
		)
	)
}

# ---- Dispatch wiring, through simultaneousCIs(method = "bootstrap") ----------

test_that("W1: the worker receives the four documented lists, carrying the call's bootstrap controls (#614)", {
	real_crit <- fetwfe:::.simultaneous_bootstrap_crit
	crit_args <- list()
	rec <- .bss_record_worker(testthat::with_mocked_bindings(
		simultaneousCIs(
			.bss_fp_fit,
			family = "cohort",
			method = "bootstrap",
			alpha = 0.1,
			B = 7,
			seed = 11L,
			multiplier = "mammen",
			lambda_c = 0.7,
			riesz_max_iter = 321,
			riesz_tol = 1e-7,
			cv_time_budget = 1e6
		),
		.simultaneous_bootstrap_crit = function(F_mat, ...) {
			crit_args[[length(crit_args) + 1L]] <<- list(...)[c(
				"alpha",
				"B",
				"multiplier",
				"seed"
			)]
			real_crit(F_mat, ...)
		},
		.package = "fetwfe"
	))
	expect_s3_class(rec$result, "simultaneous_cis")
	expect_identical(
		rec$boot_opts,
		list(
			alpha = 0.1,
			B = 7L,
			seed = 11L,
			multiplier = "mammen",
			lambda_c = 0.7,
			riesz_max_iter = 321L,
			riesz_tol = 1e-7,
			cv_time_budget = 1e6
		)
	)
	for (nm in names(.bss_fields)) {
		expect_identical(names(rec[[nm]]), .bss_fields[[nm]])
	}
	for (fld in .bss_fields$highdim_spec) {
		expect_null(rec$highdim_spec[[fld]])
	}
	expect_null(rec$family_spec[["J_list"]])
	# The critical value is drawn at the call's controls, not at defaults.
	expect_length(crit_args, 1L)
	expect_identical(
		crit_args[[1L]],
		rec$boot_opts[c("alpha", "B", "multiplier", "seed")]
	)
	# The result reports the controls the band was drawn at.
	expect_identical(
		unclass(rec$result)[c("alpha", "B", "seed", "multiplier")],
		rec$boot_opts[c("alpha", "B", "seed", "multiplier")]
	)
	expect_identical(rec$result$family, "cohort")
})

test_that("W2: the worker's event_study J_list is the one the analytic path builds (#614)", {
	real_var2 <- fetwfe:::.assemble_joint_cov_var2
	analytic_j <- list()
	testthat::with_mocked_bindings(
		simultaneousCIs(.bss_fp_fit, family = "event_study"),
		.assemble_joint_cov_var2 = function(J_list, ...) {
			analytic_j[[length(analytic_j) + 1L]] <<- J_list
			real_var2(J_list = J_list, ...)
		},
		.package = "fetwfe"
	)
	expect_length(analytic_j, 1L)

	rec <- .bss_record_worker(simultaneousCIs(
		.bss_fp_fit,
		family = "event_study",
		method = "bootstrap",
		B = 20,
		seed = 1L
	))
	expect_false(is.null(rec$family_spec[["J_list"]]))
	expect_equal(rec$family_spec[["J_list"]], analytic_j[[1L]])
	expect_null(rec$highdim_spec[["j_cells"]])
})

test_that("W3: high-dimensional cohort targets and a_att come from the fit's slots (#614)", {
	skip_on_cran()
	fit <- .bss_hd_fit(1)
	rec <- .bss_record_worker(simultaneousCIs(
		fit,
		family = "cohort",
		method = "bootstrap",
		B = 20,
		seed = 1L
	))
	expect_identical(rec$result$regime, "high-dimensional")
	ref <- .bss_hd_reference(fit, "cohort")
	expect_equal(rec$highdim_spec[["targets"]], ref$targets)
	# The reference weights cohorts by `fit$cohort_probs`, as debiasedATT()
	# does, not by `fit$cohort_probs_overall`.
	expect_equal(rec$highdim_spec[["a_att"]], ref$a_att)
	expect_null(rec$highdim_spec[["cell_targets"]])
	expect_null(rec$highdim_spec[["j_cells"]])
	expect_null(rec$family_spec[["J_list"]])
})

test_that("W4: high-dimensional event_study cell targets and cell Jacobians come from the fit's slots (#614)", {
	skip_on_cran()
	fit <- .bss_hd_fit(1)
	rec <- .bss_record_worker(simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 20,
		seed = 1L
	))
	expect_identical(rec$result$regime, "high-dimensional")
	ref <- .bss_hd_reference(fit, "event_study")
	expect_equal(rec$highdim_spec[["targets"]], ref$targets)
	expect_equal(rec$highdim_spec[["cell_targets"]], ref$cell_targets)
	expect_equal(rec$highdim_spec[["j_cells"]], ref$j_cells)
	expect_false(is.null(rec$family_spec[["J_list"]]))
})

test_that("W5: the #304 empty-support fall-through reaches the worker with the high-dimensional directions (#614)", {
	skip_on_cran()
	fit <- .bss_hd_fit(6)
	rec <- .bss_record_worker(simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 20,
		seed = 1L
	))
	expect_type(rec$fit_ctx$sel_treat_inds_shifted, "integer")
	expect_length(rec$fit_ctx$sel_treat_inds_shifted, 0L)
	expect_identical(dim(rec$family_spec$Psi), c(rec$family_spec$K, 0L))
	expect_null(rec$family_spec[["J_list"]])
	expect_false(is.null(rec$highdim_spec[["targets"]]))
	expect_false(is.null(rec$highdim_spec[["j_cells"]]))
	expect_identical(rec$result$regime, "high-dimensional")
	expect_true(all(is.finite(as.matrix(rec$result$ci[.bss_ci_cols]))))
})

test_that("W6: a high-dimensional add_ridge = TRUE fit hands the worker its ridge-augmented response (#614)", {
	skip_on_cran()
	fit <- .bss_hd_fit(1, add_ridge = TRUE)
	rec <- .bss_record_worker(simultaneousCIs(
		fit,
		family = "cohort",
		method = "bootstrap",
		B = 20,
		seed = 1L
	))
	expect_length(rec$fit_ctx$y_final, fit$N * fit$T + fit$p)
	expect_identical(rec$result$regime, "high-dimensional")
	expect_true(all(is.finite(as.matrix(rec$result$ci[.bss_ci_cols]))))
})

test_that("W7: var_ref and w2 reach the bootstrap critical value as the analytic band computes them (#614)", {
	num_treats <- length(.bss_fp_fit$treat_inds)
	# Rows of unequal norm: w2 = rowSums(contrasts^2) = c(16, 1.5625).
	contrasts <- matrix(0, 2L, num_treats)
	contrasts[1L, 1:4] <- 2
	contrasts[2L, 5:6] <- c(1, 0.75)

	real_gaussian <- fetwfe:::.simultaneous_cis_analytic_gaussian
	analytic <- list()
	testthat::with_mocked_bindings(
		simultaneousCIs(.bss_fp_fit, family = "custom", contrasts = contrasts),
		.simultaneous_cis_analytic_gaussian = function(...) {
			analytic[[length(analytic) + 1L]] <<- list(...)[c("var_ref", "w2")]
			real_gaussian(...)
		},
		.package = "fetwfe"
	)
	expect_length(analytic, 1L)

	real_crit <- fetwfe:::.simultaneous_bootstrap_crit
	crit_args <- list()
	rec <- .bss_record_worker(testthat::with_mocked_bindings(
		simultaneousCIs(
			.bss_fp_fit,
			family = "custom",
			contrasts = contrasts,
			method = "bootstrap",
			B = 20,
			seed = 1L
		),
		.simultaneous_bootstrap_crit = function(F_mat, ...) {
			crit_args[[length(crit_args) + 1L]] <<- list(...)[c(
				"var_ref",
				"w2"
			)]
			real_crit(F_mat, ...)
		},
		.package = "fetwfe"
	))
	expect_equal(rec$family_spec$w2, rowSums(contrasts^2))
	expect_equal(rec$fit_ctx$var_ref, analytic[[1L]]$var_ref)
	expect_equal(rec$family_spec$w2, analytic[[1L]]$w2)
	expect_length(crit_args, 1L)
	expect_identical(crit_args[[1L]]$var_ref, rec$fit_ctx$var_ref)
	expect_identical(crit_args[[1L]]$w2, rec$family_spec$w2)
})

test_that("W8: high-dimensional targets follow a non-default fusion transform (#614)", {
	skip_on_cran()
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 22,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	dat <- simulateData(
		coefs,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	fit_with <- function(...) {
		fetwfe(
			pdata = dat$pdata,
			time_var = dat$time_var,
			unit_var = dat$unit_var,
			treatment = dat$treatment,
			response = dat$response,
			covs = dat$covs,
			q = 0.5,
			verbose = FALSE,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			...
		)
	}
	nt <- length(.bss_hd_fit(1)$treat_inds)
	# One fit with a user fusion_matrix and one with the event_study fusion
	# structure.
	for (fit in list(
		fit_with(fusion_matrix = 2 * diag(nt)),
		fit_with(fusion_structure = "event_study")
	)) {
		rec <- .bss_record_worker(simultaneousCIs(
			fit,
			family = "cohort",
			method = "bootstrap",
			B = 20,
			seed = 1L
		))
		expect_identical(rec$result$regime, "high-dimensional")
		expect_equal(
			rec$highdim_spec[["targets"]],
			.bss_hd_reference(fit, "cohort")$targets
		)
	}
})

# ---- Composition: each new function is on the production route ---------------

test_that("C1: the worker's result carries the fixed-p channel, the adjusted p-values and the diagnostics step (#614)", {
	call_boot <- function() {
		simultaneousCIs(
			.bss_fp_fit,
			family = "cohort",
			method = "bootstrap",
			B = 50,
			seed = 1L
		)
	}
	unmocked <- call_boot()
	sentinel_p <- seq(0.11, by = 0.01, length.out = nrow(unmocked$ci))
	real_fixedp <- fetwfe:::.simultaneous_bootstrap_regression_fixedp
	real_attach <- fetwfe:::.attach_simultaneous_bootstrap_diagnostics
	mocked <- testthat::with_mocked_bindings(
		call_boot(),
		.simultaneous_bootstrap_regression_fixedp = function(...) {
			reg <- real_fixedp(...)
			reg$estimates_used <- reg$estimates_used + 100
			reg
		},
		.simultaneous_bootstrap_adjusted_p = function(bc, estimates_used) {
			sentinel_p
		},
		.attach_simultaneous_bootstrap_diagnostics = function(out, ...) {
			out <- real_attach(out, ...)
			out$c1_sentinel <- "attached"
			out
		},
		.package = "fetwfe"
	)
	for (col in .bss_ci_cols) {
		expect_equal(mocked$ci[[col]], unmocked$ci[[col]] + 100)
	}
	expect_identical(mocked$adjusted_p_values, sentinel_p)
	expect_identical(mocked$c1_sentinel, "attached")
	expect_s3_class(mocked, "simultaneous_cis")
})

test_that("C2: simultaneousCIs(method = 'bootstrap') returns the dispatch helper's result (#614)", {
	sentinel <- structure(list(tag = "C2"), class = "c2_sentinel")
	res <- testthat::with_mocked_bindings(
		simultaneousCIs(
			.bss_fp_fit,
			family = "cohort",
			method = "bootstrap",
			B = 20,
			seed = 1L
		),
		.simultaneous_cis_bootstrap_dispatch = function(...) sentinel,
		.package = "fetwfe"
	)
	expect_identical(res, sentinel)
})

test_that("C3: the worker calls the feasibility helper on a fixed-p fit (#614)", {
	expect_warning(
		testthat::with_mocked_bindings(
			simultaneousCIs(
				.bss_fp_fit,
				family = "cohort",
				method = "bootstrap",
				B = 20,
				seed = 1L
			),
			.warn_simultaneous_bootstrap_feasibility = function(
				F_mat,
				cell_diag
			) {
				warning("C3 feasibility-helper sentinel", call. = FALSE)
				invisible(NULL)
			},
			.package = "fetwfe"
		),
		"C3 feasibility-helper sentinel",
		fixed = TRUE
	)
})

test_that("C4: the high-dimensional regression helper sets the high-dimensional band center (#614)", {
	skip_on_cran()
	fit <- .bss_hd_fit(1)
	call_boot <- function() {
		simultaneousCIs(
			fit,
			family = "cohort",
			method = "bootstrap",
			B = 50,
			seed = 1L
		)
	}
	unmocked <- call_boot()
	real_highdim <- fetwfe:::.simultaneous_bootstrap_regression_highdim
	mocked <- testthat::with_mocked_bindings(
		call_boot(),
		.simultaneous_bootstrap_regression_highdim = function(...) {
			reg <- real_highdim(...)
			reg$estimates_used <- reg$estimates_used + 100
			reg
		},
		.package = "fetwfe"
	)
	expect_identical(mocked$regime, "high-dimensional")
	for (col in .bss_ci_cols) {
		expect_equal(mocked$ci[[col]], unmocked$ci[[col]] + 100)
	}
})

# ---- Direct unit tests of each helper ------------------------------------------

test_that("D1: .simultaneous_cis_bootstrap_dispatch() adds J_list and an all-NULL highdim_spec on a fixed-p fit (#614)", {
	captured <- NULL
	testthat::with_mocked_bindings(
		simultaneousCIs(
			.bss_fp_fit,
			family = "event_study",
			method = "bootstrap",
			B = 20,
			seed = 1L
		),
		.simultaneous_cis_bootstrap_dispatch = function(...) {
			captured <<- list(...)
			NULL
		},
		.package = "fetwfe"
	)
	expect_identical(captured$highdim_fetwfe_bootstrap, FALSE)
	expect_identical(
		names(captured$family_spec),
		setdiff(.bss_fields$family_spec, "J_list")
	)

	received <- NULL
	out <- testthat::with_mocked_bindings(
		fetwfe:::.simultaneous_cis_bootstrap_dispatch(
			x = captured$x,
			highdim_fetwfe_bootstrap = FALSE,
			boot_opts = captured$boot_opts,
			fit_ctx = captured$fit_ctx,
			family_spec = captured$family_spec,
			psi_tes_mat = captured$psi_tes_mat,
			first_inds = captured$first_inds,
			cohort_offsets_int = captured$cohort_offsets_int,
			d_inv_treat_sel = captured$d_inv_treat_sel
		),
		.simultaneous_cis_bootstrap = function(
			boot_opts,
			fit_ctx,
			family_spec,
			highdim_spec
		) {
			received <<- list(
				boot_opts = boot_opts,
				fit_ctx = fit_ctx,
				family_spec = family_spec,
				highdim_spec = highdim_spec
			)
			"D1 worker return"
		},
		.package = "fetwfe"
	)
	expect_identical(out, "D1 worker return")
	expect_identical(received$boot_opts, captured$boot_opts)
	expect_identical(received$fit_ctx, captured$fit_ctx)
	expect_identical(names(received$family_spec), .bss_fields$family_spec)
	expect_identical(
		received$family_spec[names(captured$family_spec)],
		captured$family_spec
	)
	expected_j_list <- fetwfe:::.build_j_list_for_family(
		family = "event_study",
		K = captured$family_spec$K,
		G = captured$fit_ctx$G,
		T = captured$fit_ctx$T,
		cohort_offsets_int = captured$cohort_offsets_int,
		first_inds = captured$first_inds,
		cohort_probs_overall = captured$fit_ctx$cohort_probs_overall,
		d_inv_treat_sel = captured$d_inv_treat_sel
	)
	expect_false(is.null(received$family_spec[["J_list"]]))
	expect_equal(received$family_spec[["J_list"]], expected_j_list)
	expect_identical(
		received$highdim_spec,
		list(targets = NULL, a_att = NULL, cell_targets = NULL, j_cells = NULL)
	)

	# A J_list the helper receives is replaced, not kept beside the new one.
	received <- NULL
	testthat::with_mocked_bindings(
		fetwfe:::.simultaneous_cis_bootstrap_dispatch(
			x = captured$x,
			highdim_fetwfe_bootstrap = FALSE,
			boot_opts = captured$boot_opts,
			fit_ctx = captured$fit_ctx,
			family_spec = c(captured$family_spec, list(J_list = "stale")),
			psi_tes_mat = captured$psi_tes_mat,
			first_inds = captured$first_inds,
			cohort_offsets_int = captured$cohort_offsets_int,
			d_inv_treat_sel = captured$d_inv_treat_sel
		),
		.simultaneous_cis_bootstrap = function(
			boot_opts,
			fit_ctx,
			family_spec,
			highdim_spec
		) {
			received <<- list(family_spec = family_spec)
			NULL
		},
		.package = "fetwfe"
	)
	expect_identical(names(received$family_spec), .bss_fields$family_spec)
	expect_equal(received$family_spec[["J_list"]], expected_j_list)
})

test_that("D2: .simultaneous_bootstrap_regression_fixedp() builds F_reg on the zero-padded selected support (#614)", {
	for (fit in list(.bss_fp_fit, .bss_fp_etwfe)) {
		rec <- .bss_record_worker(simultaneousCIs(
			fit,
			family = "cohort",
			method = "bootstrap",
			B = 20,
			seed = 1L
		))
		fc <- rec$fit_ctx
		fs <- rec$family_spec
		reg <- fetwfe:::.simultaneous_bootstrap_regression_fixedp(fc, fs)

		# Zero-pad over the full design, then keep the selected columns.
		psi_padded <- matrix(0, ncol(fc$X_final), fs$K)
		psi_padded[fc$treat_inds[fc$sel_treat_inds_shifted], ] <- fs$Psi
		if (all(is.na(fc$sel_feat_inds))) {
			X_sel <- fc$X_final
			psi_sel <- psi_padded
		} else {
			X_sel <- fc$X_final[, fc$sel_feat_inds, drop = FALSE]
			psi_sel <- psi_padded[fc$sel_feat_inds, , drop = FALSE]
		}
		expect_equal(
			reg$F_mat,
			fetwfe:::.build_regression_if(
				X_sel,
				fc$y_final,
				fc$N,
				fc$T,
				psi_sel
			)
		)
		expect_false(attr(reg$F_mat, "highdim"))
		expect_identical(names(reg), .bss_reg_fields)
		expect_identical(reg$estimates_used, fs$estimates)
		for (fld in c("A_db", "cell_diag", "lambda_c_used", "lambda_cv")) {
			expect_null(reg[[fld]])
		}
	}
	# The selecting fit really does pad: some treatment cells are unselected.
	expect_lt(
		sum(.bss_fp_fit$internal$theta_hat[-1][.bss_fp_fit$treat_inds] != 0),
		length(.bss_fp_fit$treat_inds)
	)
})

test_that("D3: .simultaneous_bootstrap_regression_highdim() wires the nuisance, the penalty and both IF builders (#614)", {
	# Synthetic inputs: N = 3 units, T = 2 periods, p = 8 > N*T = 6.
	N <- 3L
	T_ <- 2L
	n <- N * T_
	p <- 8L
	K <- 2L
	num_treats <- 3L
	X <- matrix(sin(seq_len(n * p)), n, p)
	y_ridge <- c(cos(seq_len(n)), rep(0.25, p)) # N*T + p, as on add_ridge fits
	targets <- matrix(seq_len(p * K) / 10, p, K)
	cell_targets <- matrix(cos(seq_len(p * num_treats)), p, num_treats)
	a_att <- seq_len(p) / p
	theta_q1 <- c(0.5, seq(-0.4, 0.3, length.out = p))
	F_mock <- matrix(c(0.3, -0.1, 0.2, 0.05, 0.4, -0.25), N, K)
	tau_db <- c(1.5, -0.5, 2)
	diag_effects <- list(
		feasibility = c(0.01, 0.02),
		converged = c(TRUE, TRUE),
		lambda_node = c(0.5, 0.6)
	)
	diag_cells <- list(
		feasibility = c(0.03, 0.04, 0.05),
		converged = c(TRUE, FALSE, TRUE),
		lambda_node = c(0.7, 0.8, 0.9)
	)
	cv_return <- list(
		lambda_c = 0.37,
		fallback = FALSE,
		fallback_reason = NA_character_,
		cv_loss = c(1, 2),
		feasible = c(TRUE, TRUE),
		bailed = c(FALSE, FALSE),
		mult_grid = c(0.5, 1)
	)
	boot_opts <- list(
		alpha = 0.05,
		B = 10L,
		seed = 1L,
		multiplier = "rademacher",
		lambda_c = 0.6,
		riesz_max_iter = 77L,
		riesz_tol = 3e-5,
		cv_time_budget = 12.5
	)
	fit_ctx <- list(
		X_final = X,
		y_final = y_ridge,
		N = N,
		T = T_,
		G = 2L,
		treat_inds = 2:4,
		sel_feat_inds = 1:4,
		sel_treat_inds_shifted = 1:3,
		theta_sel = c(1, 2, 3),
		cohort_probs_overall = c(0.3, 0.3, 0.4),
		var_ref = 1
	)
	family_spec <- list(
		family = "event_study",
		K = K,
		Psi = matrix(1, num_treats, K),
		estimates = c(9, 9),
		effect_labels = c("a", "b"),
		pointwise_crit = 1.96,
		bonferroni_crit = 2.24,
		w2 = c(1, 1),
		J_list = NULL
	)
	j_cells_g2 <- list(
		matrix(c(0.5, 0, 0.5, 0, 0, 1), 2L, num_treats),
		matrix(c(0.2, 0.3, 0, 0.4, 0.1, 0), 2L, num_treats)
	)
	highdim_spec <- list(
		targets = targets,
		a_att = a_att,
		cell_targets = cell_targets,
		j_cells = j_cells_g2
	)

	run <- function(boot_opts, fit_ctx, family_spec, highdim_spec) {
		calls <- new.env(parent = emptyenv())
		reg <- testthat::with_mocked_bindings(
			fetwfe:::.simultaneous_bootstrap_regression_highdim(
				boot_opts = boot_opts,
				fit_ctx = fit_ctx,
				family_spec = family_spec,
				highdim_spec = highdim_spec
			),
			.fit_q1_nuisance = function(
				X_final,
				y_final,
				N,
				T,
				cv_folds = 10L
			) {
				calls$q1 <- list(
					X_final = X_final,
					y_final = y_final,
					N = N,
					T = T
				)
				theta_q1
			},
			.cv_lambda_node = function(
				Sig_full,
				a,
				X,
				N_units,
				T,
				mult_grid = c(0.15, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0),
				nfolds = 5L,
				riesz_max_iter = 5000L,
				riesz_tol = 1e-9,
				gate_max_iter = 500L,
				cv_fold_max_iter = NULL,
				cv_time_budget = Inf
			) {
				calls$cv <- list(
					Sig = Sig_full,
					a = a,
					X = X,
					riesz_max_iter = riesz_max_iter,
					riesz_tol = riesz_tol,
					cv_time_budget = cv_time_budget
				)
				cv_return
			},
			.build_regression_if_highdim = function(
				X,
				resid,
				N,
				T,
				targets,
				lambda_c = 1.0,
				riesz_max_iter = 5000L,
				riesz_tol = 1e-9,
				Sig = NULL
			) {
				calls$reg_if <- list(
					resid = resid,
					targets = targets,
					lambda_c = lambda_c,
					riesz_max_iter = riesz_max_iter,
					riesz_tol = riesz_tol,
					Sig = Sig
				)
				F_out <- F_mock
				attr(F_out, "highdim") <- TRUE
				attr(F_out, "diagnostics") <- diag_effects
				F_out
			},
			.build_debiased_treat_cells_highdim = function(
				X,
				resid,
				N,
				T,
				theta_q1_slopes,
				cell_targets,
				lambda_c = 1.0,
				riesz_max_iter = 5000L,
				riesz_tol = 1e-9,
				Sig = NULL
			) {
				calls$cells <- list(
					resid = resid,
					theta_q1_slopes = theta_q1_slopes,
					cell_targets = cell_targets,
					lambda_c = lambda_c,
					riesz_max_iter = riesz_max_iter,
					riesz_tol = riesz_tol,
					Sig = Sig
				)
				list(tau_db = tau_db, diagnostics = diag_cells)
			},
			.package = "fetwfe"
		)
		list(reg = reg, calls = as.list(calls))
	}
	# A_db[g, k] = sum_j j_cells[[k]][g, j] * tau_db[j], written out.
	repool <- function(j_cells, G) {
		A <- matrix(0, G, length(j_cells))
		for (k in seq_along(j_cells)) {
			for (g in seq_len(G)) {
				A[g, k] <- sum(j_cells[[k]][g, ] * tau_db)
			}
		}
		A
	}
	sig_expected <- crossprod(X) / n

	# --- Fixed lambda_c, event_study, G = 2. ---
	out <- run(boot_opts, fit_ctx, family_spec, highdim_spec)
	reg <- out$reg
	calls <- out$calls
	expect_identical(names(reg), .bss_reg_fields)
	expect_identical(calls$q1$y_final, y_ridge[seq_len(n)])
	expect_identical(calls$q1$X_final, X)
	expect_identical(calls$q1$N, N)
	expect_identical(calls$q1$T, T_)
	expect_equal(
		calls$reg_if$resid,
		as.numeric(y_ridge[seq_len(n)] - theta_q1[1] - X %*% theta_q1[-1])
	)
	expect_identical(calls$cells$resid, calls$reg_if$resid)
	expect_equal(
		reg$estimates_used,
		colSums(targets * theta_q1[-1]) + colSums(F_mock) / n
	)
	expect_identical(calls$reg_if$targets, targets)
	expect_identical(calls$cells$cell_targets, cell_targets)
	expect_identical(calls$cells$theta_q1_slopes, theta_q1[-1])
	expect_equal(calls$reg_if$Sig, sig_expected)
	expect_identical(calls$cells$Sig, calls$reg_if$Sig)
	expect_identical(calls$reg_if$lambda_c, 0.6)
	expect_identical(calls$cells$lambda_c, 0.6)
	for (builder in c("reg_if", "cells")) {
		expect_identical(calls[[builder]]$riesz_max_iter, 77L)
		expect_identical(calls[[builder]]$riesz_tol, 3e-5)
	}
	expect_null(calls$cv)
	expect_null(reg$lambda_cv)
	expect_identical(reg$lambda_c_used, 0.6)
	expect_true(attr(reg$F_mat, "highdim"))
	expect_identical(reg$cell_diag, diag_cells)
	expect_equal(reg$A_db, repool(j_cells_g2, 2L))
	expect_identical(dim(reg$A_db), c(2L, K))

	# --- lambda_c = "cv": the CV node resolves the constant both builders use. ---
	out_cv <- run(
		modifyList(boot_opts, list(lambda_c = "cv")),
		fit_ctx,
		family_spec,
		highdim_spec
	)
	calls_cv <- out_cv$calls
	expect_identical(calls_cv$cv$a, a_att)
	expect_identical(calls_cv$cv$X, X)
	expect_equal(calls_cv$cv$Sig, sig_expected)
	expect_identical(calls_cv$cv$riesz_max_iter, 77L)
	expect_identical(calls_cv$cv$riesz_tol, 3e-5)
	expect_identical(calls_cv$cv$cv_time_budget, 12.5)
	expect_identical(calls_cv$reg_if$Sig, calls_cv$cv$Sig)
	expect_identical(out_cv$reg$lambda_cv, cv_return)
	expect_identical(out_cv$reg$lambda_c_used, 0.37)
	expect_identical(calls_cv$reg_if$lambda_c, 0.37)
	expect_identical(calls_cv$cells$lambda_c, 0.37)

	# --- G == 1: A_db stays a 1 x K matrix. ---
	j_cells_g1 <- list(
		matrix(c(0.5, 0.25, 0.25), 1L, num_treats),
		matrix(c(0, 1, 0), 1L, num_treats)
	)
	fit_ctx_g1 <- fit_ctx
	fit_ctx_g1$G <- 1L
	highdim_spec_g1 <- highdim_spec
	highdim_spec_g1$j_cells <- j_cells_g1
	out_g1 <- run(boot_opts, fit_ctx_g1, family_spec, highdim_spec_g1)
	expect_true(is.matrix(out_g1$reg$A_db))
	expect_identical(dim(out_g1$reg$A_db), c(1L, K))
	expect_equal(out_g1$reg$A_db, repool(j_cells_g1, 1L))

	# --- A family without the propensity channel builds no cell directions. ---
	out_cohort <- run(
		boot_opts,
		fit_ctx,
		modifyList(family_spec, list(family = "cohort")),
		list(
			targets = targets,
			a_att = a_att,
			cell_targets = NULL,
			j_cells = NULL
		)
	)
	expect_null(out_cohort$calls$cells)
	expect_identical(names(out_cohort$reg), .bss_reg_fields)
	expect_null(out_cohort$reg$A_db)
	expect_null(out_cohort$reg$cell_diag)
})

test_that("D4: .simultaneous_bootstrap_adjusted_p() gives max-T p-values floored at the pointwise p-value (#614)", {
	estimates <- c(1.2, -0.7)
	ses <- c(0.5, 0.2)
	t_stat <- abs(estimates) / ses # 2.4 and 3.5

	# Single non-degenerate effect branch: boot_max is NULL.
	bc_null <- list(
		crit = stats::qnorm(0.975),
		ses = ses,
		nondeg = c(TRUE, TRUE),
		boot_max = NULL
	)
	expect_equal(
		fetwfe:::.simultaneous_bootstrap_adjusted_p(bc_null, estimates),
		2 * stats::pnorm(-t_stat)
	)

	# Monte Carlo branch: effect 1's share of draws >= 2.4 is 0.2, above its
	# pointwise p; no draw reaches 3.5, so effect 2 takes the pointwise floor.
	bc_mc <- list(
		crit = 2.5,
		ses = ses,
		nondeg = c(TRUE, TRUE),
		boot_max = c(0.5, 1, 1.5, 2, 3)
	)
	adj <- fetwfe:::.simultaneous_bootstrap_adjusted_p(bc_mc, estimates)
	expect_equal(adj[1L], 0.2)
	expect_equal(adj[2L], 2 * stats::pnorm(-3.5))
	expect_gt(adj[2L], mean(bc_mc$boot_max >= t_stat[2L]))

	# Degenerate effects get NA: a nondeg = FALSE effect, and a zero SE.
	bc_deg <- modifyList(bc_mc, list(nondeg = c(FALSE, TRUE)))
	adj_deg <- fetwfe:::.simultaneous_bootstrap_adjusted_p(bc_deg, estimates)
	expect_identical(adj_deg[1L], NA_real_)
	expect_equal(adj_deg[2L], 2 * stats::pnorm(-3.5))
	bc_zero_se <- modifyList(bc_mc, list(ses = c(0, 0.2)))
	expect_identical(
		fetwfe:::.simultaneous_bootstrap_adjusted_p(bc_zero_se, estimates)[1L],
		NA_real_
	)
})

test_that("D5: .warn_simultaneous_bootstrap_feasibility() counts infeasible effect and cell directions (#614)", {
	hd_F <- function(feasibility, converged) {
		F_mat <- matrix(0, 3L, length(feasibility))
		attr(F_mat, "highdim") <- TRUE
		attr(F_mat, "diagnostics") <- list(
			feasibility = feasibility,
			converged = converged,
			lambda_node = rep(1, length(feasibility))
		)
		F_mat
	}
	catch_warnings <- function(expr) {
		msgs <- character(0)
		value <- withCallingHandlers(expr, warning = function(w) {
			msgs <<- c(msgs, conditionMessage(w))
			invokeRestart("muffleWarning")
		})
		list(value = value, msgs = msgs)
	}
	expected_tail <- paste0(
		" high-dimensional nodewise debiasing direction(s) (effect and/or ",
		"cohort-cell) did not meet the feasibility constraint / converge; ",
		"those simultaneous bands may be unreliable. Raise `riesz_max_iter` ",
		"and/or `lambda_c` and inspect the returned `feasibility` / ",
		"`converged` (per-effect) and `propensity_feasibility` / ",
		"`propensity_converged` (per-cohort-cell) diagnostics."
	)

	# One infeasible effect direction of two, no cell directions.
	res <- catch_warnings(fetwfe:::.warn_simultaneous_bootstrap_feasibility(
		hd_F(c(0.1, 5), c(TRUE, TRUE)),
		cell_diag = NULL
	))
	expect_null(res$value)
	expect_identical(
		res$msgs,
		paste0("simultaneousCIs(): 1 of 2", expected_tail)
	)

	# The cell directions are folded into the count: one bad effect and one
	# non-converged cell, of two effects and three cells.
	cell_diag <- list(
		feasibility = c(0.1, 0.1, 0.1),
		converged = c(TRUE, FALSE, TRUE),
		lambda_node = c(1, 1, 1)
	)
	expect_warning(
		fetwfe:::.warn_simultaneous_bootstrap_feasibility(
			hd_F(c(0.1, 5), c(TRUE, TRUE)),
			cell_diag = cell_diag
		),
		"simultaneousCIs(): 2 of 5 high-dimensional",
		fixed = TRUE
	)

	# A feasible but non-converged effect direction counts, and so does a
	# converged but infeasible cell direction.
	expect_warning(
		fetwfe:::.warn_simultaneous_bootstrap_feasibility(
			hd_F(c(0.1, 0.2), c(TRUE, FALSE)),
			cell_diag = NULL
		),
		"simultaneousCIs(): 1 of 2 high-dimensional",
		fixed = TRUE
	)
	expect_warning(
		fetwfe:::.warn_simultaneous_bootstrap_feasibility(
			hd_F(c(0.1, 0.2), c(TRUE, TRUE)),
			cell_diag = modifyList(
				cell_diag,
				list(
					feasibility = c(0.1, 5, 0.1),
					converged = c(TRUE, TRUE, TRUE)
				)
			)
		),
		"simultaneousCIs(): 1 of 5 high-dimensional",
		fixed = TRUE
	)

	# Feasible directions, and a fixed-p F_mat, do not warn.
	expect_silent(fetwfe:::.warn_simultaneous_bootstrap_feasibility(
		hd_F(c(0.1, 0.2), c(TRUE, TRUE)),
		cell_diag = modifyList(cell_diag, list(converged = c(TRUE, TRUE, TRUE)))
	))
	fixed_p_F <- hd_F(c(0.1, 5), c(TRUE, FALSE))
	attr(fixed_p_F, "highdim") <- FALSE
	expect_silent(fetwfe:::.warn_simultaneous_bootstrap_feasibility(
		fixed_p_F,
		cell_diag = cell_diag
	))
})

test_that("D6: .attach_simultaneous_bootstrap_diagnostics() appends the high-dimensional fields (#614)", {
	out <- structure(
		list(ci = data.frame(effect = c("a", "b")), K = 2L),
		class = "simultaneous_cis"
	)
	F_hd <- matrix(0, 3L, 2L)
	attr(F_hd, "highdim") <- TRUE
	attr(F_hd, "diagnostics") <- list(
		feasibility = c(0.01, 0.02),
		converged = c(TRUE, FALSE),
		lambda_node = c(0.5, 0.6)
	)
	lambda_cv <- list(
		lambda_c = 0.37,
		fallback = TRUE,
		fallback_reason = "time",
		cv_loss = c(NA_real_, NA_real_),
		feasible = c(TRUE, FALSE),
		bailed = c(FALSE, FALSE),
		mult_grid = c(0.5, 1)
	)
	cell_diag <- list(
		feasibility = c(0.03, 0.04, 0.05),
		converged = c(TRUE, TRUE, FALSE),
		lambda_node = c(0.7, 0.8, 0.9)
	)

	# lambda_c = "cv" with per-cell diagnostics.
	cv_out <- fetwfe:::.attach_simultaneous_bootstrap_diagnostics(
		out,
		F_mat = F_hd,
		lambda_c = "cv",
		lambda_c_used = 0.37,
		lambda_cv = lambda_cv,
		cell_diag = cell_diag
	)
	expect_identical(
		names(cv_out),
		c(
			names(out),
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
	expect_identical(cv_out$feasibility, c(0.01, 0.02))
	expect_identical(cv_out$converged, c(TRUE, FALSE))
	expect_identical(cv_out$lambda_node, c(0.5, 0.6))
	expect_identical(cv_out$lambda_c, 0.37)
	expect_identical(cv_out$lambda_c_selection, "cv")
	expect_identical(
		cv_out$lambda_cv,
		lambda_cv[c(
			"cv_loss",
			"feasible",
			"mult_grid",
			"fallback",
			"fallback_reason",
			"bailed"
		)]
	)
	expect_identical(cv_out$propensity_feasibility, cell_diag$feasibility)
	expect_identical(cv_out$propensity_converged, cell_diag$converged)
	expect_identical(cv_out$propensity_lambda_node, cell_diag$lambda_node)
	expect_s3_class(cv_out, "simultaneous_cis")

	# A fixed lambda_c without per-cell diagnostics: no $lambda_cv, no
	# propensity_* fields.
	fixed_out <- fetwfe:::.attach_simultaneous_bootstrap_diagnostics(
		out,
		F_mat = F_hd,
		lambda_c = 0.6,
		lambda_c_used = 0.6,
		lambda_cv = NULL,
		cell_diag = NULL
	)
	expect_identical(
		names(fixed_out),
		c(
			names(out),
			"feasibility",
			"converged",
			"lambda_node",
			"lambda_c",
			"lambda_c_selection"
		)
	)
	expect_identical(fixed_out$lambda_c, 0.6)
	expect_identical(fixed_out$lambda_c_selection, "fixed")

	# A fixed-p F_mat leaves `out` unchanged.
	F_fp <- matrix(0, 3L, 2L)
	attr(F_fp, "highdim") <- FALSE
	expect_identical(
		fetwfe:::.attach_simultaneous_bootstrap_diagnostics(
			out,
			F_mat = F_fp,
			lambda_c = "cv",
			lambda_c_used = NULL,
			lambda_cv = lambda_cv,
			cell_diag = cell_diag
		),
		out
	)
})
