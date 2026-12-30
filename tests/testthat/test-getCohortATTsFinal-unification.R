library(testthat)
library(fetwfe)

# Unified getCohortATTsFinal() across the four fused x include_selected
# quadrants and psi_mat row-count conventions.

.build_unif_fixture <- function(seed = 118L) {
	set.seed(seed)
	N <- 8L
	T <- 4L
	G <- 2L
	d <- 2L
	num_treats <- 3L + 2L
	p <- (G + T - 1L + d) + num_treats + 4L
	X_final <- matrix(rnorm(N * T * p), nrow = N * T, ncol = p)
	y_final <- rnorm(N * T)
	treat_inds <- seq.int(G + T - 1L + d + 1L, G + T - 1L + d + num_treats)
	first_inds <- c(1L, 4L)
	c_names <- c("Cohort1", "Cohort2")
	tes <- rnorm(num_treats)
	list(
		X_final = X_final,
		y_final = y_final,
		N = N,
		T = T,
		G = G,
		p = p,
		num_treats = num_treats,
		treat_inds = treat_inds,
		first_inds = first_inds,
		c_names = c_names,
		tes = tes,
		sig_eps_sq = 0.7
	)
}

# The fixture has no covariate interactions.
.unif_cohort_atts <- function(...) {
	fetwfe:::getCohortATTsFinal(
		...,
		X_ints = NULL,
		beta_hat = NULL,
		treat_int_inds = integer(0),
		sig_eps_c_sq = NA_real_
	)
}

# Pre-unification getCohortATTsFinalOLS() copy (still calls live helpers; #547).
.legacy_getCohortATTsFinalOLS <- function(
	X_final,
	treat_inds,
	num_treats,
	first_inds,
	c_names,
	tes,
	sig_eps_sq,
	G,
	N,
	T,
	p,
	alpha = 0.05,
	se_type = "default",
	y_final = NULL
) {
	se_type <- match.arg(se_type, c("default", "cluster"))

	stopifnot(length(tes) <= num_treats)
	stopifnot(all(!is.na(tes)))
	stopifnot(nrow(X_final) == N * T)
	stopifnot(ncol(X_final) == p)
	X_to_pass <- X_final

	res <- fetwfe:::getGramInv(
		N = N,
		T = T,
		X_final = X_to_pass,
		treat_inds = treat_inds,
		num_treats = num_treats,
		calc_ses = TRUE
	)
	gram_inv <- res$gram_inv
	calc_ses <- res$calc_ses

	sandwich_full <- NULL
	treat_block_mask <- NULL

	if (identical(se_type, "cluster") && calc_ses) {
		stopifnot(!is.null(y_final))
		stopifnot(length(y_final) >= N * T)
		res <- fetwfe:::.assemble_cluster_robust_sandwich(
			X_final = X_final,
			y_final = y_final,
			N = N,
			T = T,
			treat_inds = treat_inds,
			sel_feat_inds = NULL
		)
		sandwich_full <- res$sandwich_full
		treat_block_mask <- res$treat_block_mask
	}

	cohort_tes <- rep(as.numeric(NA), G)
	cohort_te_ses <- rep(as.numeric(NA), G)
	psi_mat <- matrix(0, num_treats, G)

	for (g in 1:G) {
		inds_g <- fetwfe:::.cohort_block_inds(g, G, first_inds, num_treats)
		first_ind_g <- inds_g[1]
		last_ind_g <- inds_g[length(inds_g)]

		stopifnot(last_ind_g >= first_ind_g)
		stopifnot(all(first_ind_g:last_ind_g %in% 1:num_treats))

		cohort_tes[g] <- mean(tes[first_ind_g:last_ind_g])

		psi_g <- fetwfe:::getPsiGUnfused(
			first_ind_g,
			last_ind_g,
			sel_treat_inds_shifted = 1:num_treats
		)
		stopifnot(length(psi_g) == num_treats)
		psi_mat[, g] <- psi_g

		if (calc_ses) {
			if (identical(se_type, "cluster")) {
				psi_g_full <- numeric(length(treat_block_mask))
				psi_g_full[treat_block_mask] <- psi_g
				cohort_te_ses[g] <- sqrt(max(
					as.numeric(
						t(psi_g_full) %*%
							sandwich_full %*%
							psi_g_full
					),
					0
				))
			} else {
				cohort_te_ses[g] <- sqrt(
					sig_eps_sq *
						as.numeric(t(psi_g) %*% gram_inv %*% psi_g) /
						(N * T)
				)
			}
		}
	}

	stopifnot(length(c_names) == G)
	stopifnot(length(cohort_tes) == G)

	if (all(!is.na(gram_inv))) {
		stopifnot(length(cohort_te_ses) == G)
		cohort_te_df <- data.frame(
			c_names,
			cohort_tes,
			cohort_te_ses,
			cohort_tes - stats::qnorm(1 - alpha / 2) * cohort_te_ses,
			cohort_tes + stats::qnorm(1 - alpha / 2) * cohort_te_ses,
			fetwfe:::.compute_p_values(cohort_tes, cohort_te_ses)
		)
		names(cohort_te_ses) <- c_names
		names(cohort_tes) <- c_names
	} else {
		cohort_te_df <- data.frame(
			c_names,
			cohort_tes,
			rep(NA, G),
			rep(NA, G),
			rep(NA, G),
			rep(NA_real_, G)
		)
	}

	colnames(cohort_te_df) <- c(
		"cohort",
		"estimate",
		"se",
		"ci_low",
		"ci_high",
		"p_value"
	)
	class(cohort_te_df) <- c("catt_df", "data.frame")

	stopifnot(length(tes) == nrow(psi_mat))

	list(
		cohort_te_df = cohort_te_df,
		cohort_tes = cohort_tes,
		cohort_te_ses = cohort_te_ses,
		psi_mat = psi_mat,
		gram_inv = gram_inv,
		calc_ses = calc_ses,
		sandwich_full = sandwich_full,
		treat_block_mask = treat_block_mask
	)
}

test_that("unified getCohortATTsFinal(fused=FALSE, include_selected=FALSE) matches the pre-#118 OLS implementation", {
	fx <- .build_unif_fixture()

	expected <- .legacy_getCohortATTsFinalOLS(
		X_final = fx$X_final,
		treat_inds = fx$treat_inds,
		num_treats = fx$num_treats,
		first_inds = fx$first_inds,
		c_names = fx$c_names,
		tes = fx$tes,
		sig_eps_sq = fx$sig_eps_sq,
		G = fx$G,
		N = fx$N,
		T = fx$T,
		p = fx$p
	)

	actual <- .unif_cohort_atts(
		X_final = fx$X_final,
		sel_feat_inds = NULL,
		treat_inds = fx$treat_inds,
		num_treats = fx$num_treats,
		first_inds = fx$first_inds,
		sel_treat_inds_shifted = seq_len(fx$num_treats),
		c_names = fx$c_names,
		tes = fx$tes,
		sig_eps_sq = fx$sig_eps_sq,
		G = fx$G,
		N = fx$N,
		T = fx$T,
		fused = FALSE,
		calc_ses = TRUE,
		include_selected = FALSE
	)

	expect_equal(actual$cohort_te_df, expected$cohort_te_df, tolerance = 1e-10)
	expect_equal(
		log(actual$cohort_te_df$p_value),
		log(expected$cohort_te_df$p_value),
		tolerance = 1e-10
	)
	expect_equal(actual$cohort_tes, expected$cohort_tes, tolerance = 0)
	expect_equal(
		actual$cohort_te_ses,
		expected$cohort_te_ses,
		tolerance = 1e-10
	)
	expect_equal(actual$psi_mat, expected$psi_mat, tolerance = 0)
	expect_equal(actual$gram_inv, expected$gram_inv, tolerance = 1e-10)
	expect_equal(actual$calc_ses, expected$calc_ses)
	expect_null(actual$sandwich_full)
	expect_null(expected$sandwich_full)
	expect_null(actual$treat_block_mask)
	expect_null(expected$treat_block_mask)
	expect_null(actual$d_inv_treat_sel)
})

test_that("unified getCohortATTsFinal(fused=FALSE, include_selected=FALSE) matches the pre-#118 OLS implementation under se_type='cluster'", {
	fx <- .build_unif_fixture()

	expected <- .legacy_getCohortATTsFinalOLS(
		X_final = fx$X_final,
		treat_inds = fx$treat_inds,
		num_treats = fx$num_treats,
		first_inds = fx$first_inds,
		c_names = fx$c_names,
		tes = fx$tes,
		sig_eps_sq = fx$sig_eps_sq,
		G = fx$G,
		N = fx$N,
		T = fx$T,
		p = fx$p,
		se_type = "cluster",
		y_final = fx$y_final
	)

	actual <- .unif_cohort_atts(
		X_final = fx$X_final,
		sel_feat_inds = NULL,
		treat_inds = fx$treat_inds,
		num_treats = fx$num_treats,
		first_inds = fx$first_inds,
		sel_treat_inds_shifted = seq_len(fx$num_treats),
		c_names = fx$c_names,
		tes = fx$tes,
		sig_eps_sq = fx$sig_eps_sq,
		G = fx$G,
		N = fx$N,
		T = fx$T,
		fused = FALSE,
		calc_ses = TRUE,
		include_selected = FALSE,
		se_type = "cluster",
		y_final = fx$y_final
	)

	expect_equal(actual$cohort_te_df, expected$cohort_te_df, tolerance = 1e-10)
	expect_equal(
		log(actual$cohort_te_df$p_value),
		log(expected$cohort_te_df$p_value),
		tolerance = 1e-10
	)
	expect_equal(
		actual$cohort_te_ses,
		expected$cohort_te_ses,
		tolerance = 1e-10
	)
	expect_equal(
		actual$sandwich_full,
		expected$sandwich_full,
		tolerance = 1e-10
	)
	expect_equal(actual$treat_block_mask, expected$treat_block_mask)
})

test_that("getCohortATTsFinal(fused=TRUE, include_selected=TRUE) attaches a `selected` column matching cohort_tes != 0 (FETWFE)", {
	fx <- .build_unif_fixture()
	out <- .unif_cohort_atts(
		X_final = fx$X_final,
		sel_feat_inds = seq_len(fx$p),
		treat_inds = fx$treat_inds,
		num_treats = fx$num_treats,
		first_inds = fx$first_inds,
		sel_treat_inds_shifted = seq_len(fx$num_treats),
		c_names = fx$c_names,
		tes = fx$tes,
		sig_eps_sq = fx$sig_eps_sq,
		G = fx$G,
		N = fx$N,
		T = fx$T,
		fused = TRUE,
		calc_ses = TRUE,
		include_selected = TRUE
	)

	expect_true("selected" %in% colnames(out$cohort_te_df))
	expect_identical(out$cohort_te_df$selected, unname(out$cohort_tes != 0))
	expect_true(!is.null(out$d_inv_treat_sel))
	expect_true(is.matrix(out$d_inv_treat_sel))
	expect_equal(nrow(out$psi_mat), fx$num_treats)
	expect_equal(ncol(out$psi_mat), fx$G)
})

test_that("getCohortATTsFinal(fused=FALSE, include_selected=TRUE) attaches a `selected` column (BETWFE) but no d_inv_treat_sel", {
	fx <- .build_unif_fixture()
	out <- .unif_cohort_atts(
		X_final = fx$X_final,
		sel_feat_inds = seq_len(fx$p),
		treat_inds = fx$treat_inds,
		num_treats = fx$num_treats,
		first_inds = fx$first_inds,
		sel_treat_inds_shifted = seq_len(fx$num_treats),
		c_names = fx$c_names,
		tes = fx$tes,
		sig_eps_sq = fx$sig_eps_sq,
		G = fx$G,
		N = fx$N,
		T = fx$T,
		fused = FALSE,
		calc_ses = TRUE,
		include_selected = TRUE
	)

	expect_true("selected" %in% colnames(out$cohort_te_df))
	expect_identical(out$cohort_te_df$selected, unname(out$cohort_tes != 0))
	expect_null(out$d_inv_treat_sel)
})

test_that("getCohortATTsFinal(fused=TRUE, include_selected=FALSE) omits the `selected` column but still produces d_inv_treat_sel (API-lockdown)", {
	# No live caller uses this quadrant; pins flag orthogonality.
	fx <- .build_unif_fixture()
	out <- .unif_cohort_atts(
		X_final = fx$X_final,
		sel_feat_inds = seq_len(fx$p),
		treat_inds = fx$treat_inds,
		num_treats = fx$num_treats,
		first_inds = fx$first_inds,
		sel_treat_inds_shifted = seq_len(fx$num_treats),
		c_names = fx$c_names,
		tes = fx$tes,
		sig_eps_sq = fx$sig_eps_sq,
		G = fx$G,
		N = fx$N,
		T = fx$T,
		fused = TRUE,
		calc_ses = TRUE,
		include_selected = FALSE
	)

	expect_false("selected" %in% colnames(out$cohort_te_df))
	expect_equal(ncol(out$cohort_te_df), 6L)
	expect_true(!is.null(out$d_inv_treat_sel))
})

test_that("getCohortATTsFinal psi_mat row count tracks the calling convention (OLS vs bridge)", {
	fx <- .build_unif_fixture()

	out_ols <- .unif_cohort_atts(
		X_final = fx$X_final,
		sel_feat_inds = NULL,
		treat_inds = fx$treat_inds,
		num_treats = fx$num_treats,
		first_inds = fx$first_inds,
		sel_treat_inds_shifted = seq_len(fx$num_treats),
		c_names = fx$c_names,
		tes = fx$tes,
		sig_eps_sq = fx$sig_eps_sq,
		G = fx$G,
		N = fx$N,
		T = fx$T,
		fused = FALSE,
		calc_ses = TRUE,
		include_selected = FALSE
	)
	expect_equal(nrow(out_ols$psi_mat), fx$num_treats)
	expect_equal(ncol(out_ols$psi_mat), fx$G)

	# Co-derive sel_feat and sel_subset: getGramInv() checks matching treatment counts.
	sel_subset <- c(1L, 3L, 5L) # strict subset, length 3 < num_treats (5)
	non_treat_inds <- setdiff(seq_len(fx$p), fx$treat_inds)
	sel_feat <- sort(c(non_treat_inds, fx$treat_inds[sel_subset]))

	out_bridge <- .unif_cohort_atts(
		X_final = fx$X_final,
		sel_feat_inds = sel_feat,
		treat_inds = fx$treat_inds,
		num_treats = fx$num_treats,
		first_inds = fx$first_inds,
		sel_treat_inds_shifted = sel_subset,
		c_names = fx$c_names,
		tes = fx$tes,
		sig_eps_sq = fx$sig_eps_sq,
		G = fx$G,
		N = fx$N,
		T = fx$T,
		fused = TRUE,
		calc_ses = TRUE,
		include_selected = TRUE
	)
	expect_equal(nrow(out_bridge$psi_mat), length(sel_subset))
	expect_lt(nrow(out_bridge$psi_mat), fx$num_treats)
	expect_equal(ncol(out_bridge$psi_mat), fx$G)
})
