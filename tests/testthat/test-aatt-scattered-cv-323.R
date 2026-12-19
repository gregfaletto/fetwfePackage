# High-dimensional lambda_c = "cv" band CVs lambda_c on the same overall-ATT
# direction as debiasedATT() under scattered (non-consecutive) cohort adoption.

skip_on_cran()

.mk_panel_323 <- function(
	adopt = c(2L, 4L, 7L),
	d = 10L,
	N = 24L,
	T = 8L,
	seed = 5
) {
	set.seed(seed)
	covs <- matrix(stats::rnorm(N * d), N, d)
	cohort_of_unit <- c(
		rep(0L, N - 3L * 6L),
		rep(adopt[1], 6),
		rep(adopt[2], 6),
		rep(adopt[3], 6)
	)
	eff <- stats::setNames(c(0.5, 2.0, 3.5), as.character(adopt))
	do.call(
		rbind,
		lapply(seq_len(N), function(i) {
			g <- cohort_of_unit[i]
			df <- data.frame(
				unit = sprintf("u%02d", i),
				year = 1:T,
				treat = as.integer(g > 0 & (1:T) >= g)
			)
			for (j in 1:d) {
				df[[paste0("x", j)]] <- covs[i, j]
			}
			te <- if (g > 0) eff[[as.character(g)]] else 0
			df$y <- 0.3 *
				(1:T) /
				T +
				te * df$treat +
				0.2 * covs[i, 1] +
				stats::rnorm(T, 0, 0.4)
			df
		})
	)
}

test_that("high-dim lambda_c='cv' band CVs the same constant as debiasedATT() on scattered cohorts (#323)", {
	fit <- fetwfe(
		pdata = .mk_panel_323(),
		time_var = "year",
		unit_var = "unit",
		treatment = "treat",
		covs = paste0("x", 1:10),
		response = "y",
		q = 0.5,
		verbose = FALSE,
		gls = FALSE
	)
	expect_gte(ncol(fit$internal$X_final), nrow(fit$internal$X_final))
	G <- fit$G
	T_ <- fit$T
	num_treats <- length(fit$treat_inds)
	first_inds <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		fit,
		G = G,
		T = T_
	)$first_inds
	sizes <- diff(c(first_inds, num_treats + 1L))
	# Scattered cohort sizes differ from (T-1):(T-G), which overruns treat_inds.
	expect_identical(as.integer(sizes), c(7L, 5L, 2L))
	expect_false(identical(as.integer(sizes), as.integer((T_ - 1L):(T_ - G))))
	expect_gt(sum((T_ - 1L):(T_ - G)), num_treats)

	cohort_of_treat <- rep(seq_len(G), times = sizes)
	contrast <- numeric(num_treats)
	for (g in seq_len(G)) {
		idx <- which(cohort_of_treat == g)
		contrast[idx] <- fit$cohort_probs[g] / length(idx)
	}
	expect_equal(sum(contrast), sum(fit$cohort_probs[seq_len(G)]))

	sc <- suppressWarnings(simultaneousCIs(
		fit,
		family = "custom",
		contrasts = matrix(contrast, nrow = 1L),
		method = "bootstrap",
		B = 200,
		seed = 1,
		lambda_c = "cv"
	))
	expect_identical(sc$regime, "high-dimensional")
	db <- debiasedATT(fit, lambda_c = "cv")
	# Shared CV'd lambda_c (#295): overall-ATT band center equals debiasedATT()$att.
	expect_equal(sc$ci$estimate, db$att, tolerance = 1e-7)

	# Independent reconstruction bypassing `.build_att_theta_direction()` and
	# `.resolve_highdim_lambda_c()`.
	X <- fit$internal$X_final
	y <- as.numeric(fit$internal$y_final)
	n <- nrow(X)
	p <- ncol(X)
	N <- n / T_
	Sig <- crossprod(X) / n
	a_beta_full <- numeric(p)
	a_beta_full[fit$treat_inds] <- contrast
	A_ref <- genFullInvFusionTransformMat(
		first_inds = first_inds,
		T = T_,
		G = G,
		d = fit$d,
		num_treats = num_treats,
		fusion_structure = fit$fusion_structure,
		d_inv_treat = fit$internal$d_inv_treat
	)
	a_att_ref <- as.numeric(crossprod(A_ref, a_beta_full))
	cv_ref <- fetwfe:::.cv_lambda_node(Sig, a_att_ref, X, N, T_)
	nw_ref <- fetwfe:::.solve_nodewise(
		Sig,
		a_att_ref,
		p = p,
		N = N,
		lambda_c = cv_ref$lambda_c,
		max_iter = 5000L,
		tol = 1e-9
	)
	theta_q1_ref <- fetwfe:::.fit_q1_nuisance(X, y, N, T_)
	resid_ref <- as.numeric(y - theta_q1_ref[1] - X %*% theta_q1_ref[-1])
	att_ref <- sum(a_att_ref * theta_q1_ref[-1]) +
		mean(as.numeric((X %*% nw_ref$v) * resid_ref))

	expect_false(cv_ref$fallback)
	expect_false(identical(cv_ref$lambda_c, 1.0))
	expect_identical(sc$lambda_c_selection, "cv")
	expect_identical(db$lambda_c_selection, "cv")
	expect_identical(sc$lambda_c, cv_ref$lambda_c)
	expect_identical(db$lambda_c, cv_ref$lambda_c)
	expect_equal(sc$ci$estimate, att_ref, tolerance = 1e-6)
	expect_equal(db$att, att_ref, tolerance = 1e-6)
})
