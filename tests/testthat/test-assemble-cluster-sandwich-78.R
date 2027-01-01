library(testthat)
library(fetwfe)

# Cluster-robust sandwich assembly and computation helpers.

.build_fixture <- function(seed = 123) {
	set.seed(seed)
	N <- 6L
	T <- 5L
	p <- 10L
	X_final <- matrix(rnorm(N * T * p), nrow = N * T, ncol = p)
	y_final <- rnorm(N * T)
	list(
		X_final = X_final,
		y_final = y_final,
		N = N,
		T = T,
		p = p,
		treat_inds = c(3L, 7L)
	)
}

test_that(".assemble_cluster_robust_sandwich(sel_feat_inds = NULL) matches manual unfiltered computation", {
	fx <- .build_fixture()

	X_S_ref <- fx$X_final
	y_ref <- fx$y_final[seq_len(fx$N * fx$T)]
	ols_ref <- stats::lm.fit(cbind(1, X_S_ref), y_ref)
	sandwich_ref <- fetwfe:::.compute_cluster_robust_sandwich(
		X_S = X_S_ref,
		residuals = ols_ref$residuals,
		N = fx$N,
		T = fx$T
	)
	mask_ref <- logical(ncol(X_S_ref))
	mask_ref[fx$treat_inds] <- TRUE

	res <- fetwfe:::.assemble_cluster_robust_sandwich(
		X_final = fx$X_final,
		y_final = fx$y_final,
		N = fx$N,
		T = fx$T,
		treat_inds = fx$treat_inds,
		sel_feat_inds = NULL
	)

	expect_equal(res$sandwich_full, sandwich_ref, tolerance = 1e-12)
	expect_equal(res$treat_block_mask, mask_ref)
	expect_length(res$treat_block_mask, fx$p)
	expect_true(res$treat_block_mask[3])
	expect_true(res$treat_block_mask[7])
	expect_equal(sum(res$treat_block_mask), 2L)
})

test_that(".assemble_cluster_robust_sandwich(sel_feat_inds = <vector>) matches manual filtered computation", {
	fx <- .build_fixture()
	sel_feat_inds <- c(2L, 3L, 5L, 8L)

	X_S_ref <- fx$X_final[, sel_feat_inds, drop = FALSE]
	y_ref <- fx$y_final[seq_len(fx$N * fx$T)]
	ols_ref <- stats::lm.fit(cbind(1, X_S_ref), y_ref)
	sandwich_ref <- fetwfe:::.compute_cluster_robust_sandwich(
		X_S = X_S_ref,
		residuals = ols_ref$residuals,
		N = fx$N,
		T = fx$T
	)
	mask_ref <- sel_feat_inds %in% fx$treat_inds

	res <- fetwfe:::.assemble_cluster_robust_sandwich(
		X_final = fx$X_final,
		y_final = fx$y_final,
		N = fx$N,
		T = fx$T,
		treat_inds = fx$treat_inds,
		sel_feat_inds = sel_feat_inds
	)

	expect_equal(res$sandwich_full, sandwich_ref, tolerance = 1e-12)
	expect_equal(res$treat_block_mask, mask_ref)
	expect_length(res$treat_block_mask, length(sel_feat_inds))
	expect_equal(res$treat_block_mask, c(FALSE, TRUE, FALSE, FALSE))
})

test_that(".assemble_cluster_robust_sandwich filtered path also covers all-treatment and no-treatment selected supports", {
	fx <- .build_fixture()

	res_all_treat <- fetwfe:::.assemble_cluster_robust_sandwich(
		X_final = fx$X_final,
		y_final = fx$y_final,
		N = fx$N,
		T = fx$T,
		treat_inds = fx$treat_inds,
		sel_feat_inds = fx$treat_inds
	)
	expect_equal(res_all_treat$treat_block_mask, c(TRUE, TRUE))

	res_no_treat <- fetwfe:::.assemble_cluster_robust_sandwich(
		X_final = fx$X_final,
		y_final = fx$y_final,
		N = fx$N,
		T = fx$T,
		treat_inds = fx$treat_inds,
		sel_feat_inds = c(1L, 4L, 5L)
	)
	expect_equal(
		res_no_treat$treat_block_mask,
		c(FALSE, FALSE, FALSE)
	)
	expect_equal(sum(res_no_treat$treat_block_mask), 0L)
})

test_that(".assemble_cluster_robust_sandwich integration parity: betwfe cluster-SE fit reproduces helper output", {
	coefs <- genCoefs(
		G = 2,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 4,
		seed = 42
	)
	sim <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 42
	)
	fit <- betwfeWithSimulatedData(sim, se_type = "cluster")

	expect_s3_class(fit, "betwfe")
	expect_true(any(fit$beta_hat != 0))

	sel_feat_inds_fit <- which(fit$beta_hat != 0)

	res_helper <- fetwfe:::.assemble_cluster_robust_sandwich(
		X_final = fit$X_final,
		y_final = fit$y_final,
		N = fit$N,
		T = fit$T,
		treat_inds = fit$treat_inds,
		sel_feat_inds = sel_feat_inds_fit
	)

	expect_named(res_helper, c("sandwich_full", "treat_block_mask"))
	expect_true(is.matrix(res_helper$sandwich_full))
	expect_equal(
		dim(res_helper$sandwich_full),
		c(length(sel_feat_inds_fit), length(sel_feat_inds_fit))
	)
	expect_length(res_helper$treat_block_mask, length(sel_feat_inds_fit))
	expect_equal(
		res_helper$treat_block_mask,
		sel_feat_inds_fit %in% fit$treat_inds
	)

	# Recompute the fit's cohort SEs from the helper's sandwich. Under betwfe,
	# psi_g puts 1 / |cohort g cells| on each selected cell of cohort g.
	first_inds <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		fit,
		G = fit$G,
		T = fit$T
	)$first_inds
	sizes <- diff(c(first_inds, length(fit$treat_inds) + 1L))
	cohort_of_treat <- rep(seq_len(fit$G), times = sizes)
	psi_mat <- vapply(
		seq_len(fit$G),
		function(g) {
			cells <- fit$treat_inds[cohort_of_treat == g]
			(sel_feat_inds_fit %in% cells) / length(cells)
		},
		numeric(length(sel_feat_inds_fit))
	)
	var_of <- function(psi) sum(psi * (res_helper$sandwich_full %*% psi))
	mean_if <- fetwfe:::.fit_mean_if(fit, sel_feat_inds_fit)
	var_means <- colSums(
		(mean_if %*% psi_mat[res_helper$treat_block_mask, , drop = FALSE])^2
	)
	catt_ses_ref <- sqrt(apply(psi_mat, 2, var_of) + var_means)
	expect_true(all(catt_ses_ref > 0))
	expect_equal(unname(fit$catt_ses), catt_ses_ref, tolerance = 1e-10)

	# The regression part of the overall ATT's variance uses the same sandwich.
	expect_equal(
		fit$internal$variance_components$att_var_1,
		var_of(as.numeric(psi_mat %*% fit$cohort_probs)),
		tolerance = 1e-10
	)
})

test_that(".assemble_cluster_robust_sandwich: NULL default produces the same output as explicit NULL", {
	fx <- .build_fixture()

	res_default <- fetwfe:::.assemble_cluster_robust_sandwich(
		X_final = fx$X_final,
		y_final = fx$y_final,
		N = fx$N,
		T = fx$T,
		treat_inds = fx$treat_inds
	)
	res_explicit_null <- fetwfe:::.assemble_cluster_robust_sandwich(
		X_final = fx$X_final,
		y_final = fx$y_final,
		N = fx$N,
		T = fx$T,
		treat_inds = fx$treat_inds,
		sel_feat_inds = NULL
	)
	expect_equal(
		res_default$sandwich_full,
		res_explicit_null$sandwich_full,
		tolerance = 1e-12
	)
	expect_equal(
		res_default$treat_block_mask,
		res_explicit_null$treat_block_mask
	)
})

test_that(".compute_cluster_robust_sandwich emits helpful error", {
	set.seed(20260519)
	N <- 20L
	T <- 5L
	p_S <- 4L
	X_S_full_rank <- matrix(
		rnorm(N * T * p_S),
		nrow = N * T,
		ncol = p_S
	)
	X_S_full_rank[, 4] <- 1
	residuals <- rnorm(N * T)

	e <- tryCatch(
		fetwfe:::.compute_cluster_robust_sandwich(
			X_S = X_S_full_rank,
			residuals = residuals,
			N = N,
			T = T
		),
		error = function(e) e
	)
	expect_s3_class(e, "error")
	emsg <- if (inherits(e, "condition")) conditionMessage(e) else NA_character_
	expect_identical(emsg, fetwfe:::.SINGULAR_GRAM_NO_SE_MSG)
	# The message stands alone, with no internal call shown (#453).
	expect_null(conditionCall(e))
	# Pin literal wording alongside the constant-reuse check above.
	expect_true(grepl(
		"Gram matrix corresponding to selected features is not invertible",
		emsg,
		fixed = TRUE
	))
})

test_that(".compute_cluster_robust_sandwich matches reference N-loop", {
	set.seed(20260519)
	N <- 30L
	T <- 7L
	p_S <- 8L
	X_S <- matrix(rnorm(N * T * p_S), nrow = N * T, ncol = p_S)
	residuals <- rnorm(N * T)

	# Explicit per-unit loop baseline for the vectorized rowsum() path.
	reference_loop <- function(X_S, residuals, N, T) {
		X_S_centered <- scale(X_S, center = TRUE, scale = FALSE)
		p_S <- ncol(X_S_centered)
		gram_inv_full <- solve(crossprod(X_S_centered))
		meat <- matrix(0, nrow = p_S, ncol = p_S)
		for (i in seq_len(N)) {
			rows_i <- ((i - 1) * T + 1):(i * T)
			Xi <- X_S_centered[rows_i, , drop = FALSE]
			eps_i <- residuals[rows_i]
			XiEps <- crossprod(Xi, eps_i)
			meat <- meat + tcrossprod(XiEps)
		}
		cadjust <- N / (N - 1)
		cadjust * gram_inv_full %*% meat %*% gram_inv_full
	}

	live <- fetwfe:::.compute_cluster_robust_sandwich(X_S, residuals, N, T)
	ref <- reference_loop(X_S, residuals, N, T)
	expect_equal(live, ref, tolerance = 1e-12)
	expect_equal(dim(live), c(p_S, p_S))
})
