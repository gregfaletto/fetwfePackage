# Omega-free simultaneousCIs(method = "bootstrap") on high-dim (p >= NT)
# gls = FALSE fits, and calc_ses = FALSE rejection for analytic / fixed-p.

skip_on_cran()

# High-dim un-whitened panel (p > NT, no supplied variances).
.make_hd_panel_313 <- function() {
	set.seed(3)
	N <- 20L
	T <- 8L
	d <- 12L
	cohort_of_unit <- c(rep(0L, 8), rep(2L, 4), rep(3L, 4), rep(4L, 4))
	eff <- c(`2` = 0.5, `3` = 1.75, `4` = 3.0)
	covs <- matrix(stats::rnorm(N * d), N, d)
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

hd_nogls <- fetwfe(
	pdata = .make_hd_panel_313(),
	time_var = "year",
	unit_var = "unit",
	treatment = "treat",
	covs = paste0("x", 1:12),
	response = "y",
	q = 0.5,
	verbose = FALSE,
	gls = FALSE
)

test_that("the #313 fixture is high-dim, gls = FALSE (calc_ses = FALSE, sig_eps_sq = NA)", {
	expect_gte(
		ncol(hd_nogls$internal$X_final),
		nrow(hd_nogls$internal$X_final)
	)
	expect_false(isTRUE(hd_nogls$internal$calc_ses))
	expect_true(is.na(hd_nogls$sig_eps_sq))
})

test_that("gls = FALSE high-dim bootstrap bands run for every family (finite, high-dim)", {
	for (fam in c("event_study", "cohort", "all_post_treatment")) {
		bo <- simultaneousCIs(
			hd_nogls,
			family = fam,
			method = "bootstrap",
			B = 300,
			seed = 1
		)
		expect_s3_class(bo, "simultaneous_cis")
		expect_identical(bo$regime, "high-dimensional")
		expect_true(all(is.finite(bo$ci$simultaneous_ci_low)))
		expect_true(all(is.finite(bo$ci$simultaneous_ci_high)))
		expect_true(all(
			c("feasibility", "converged", "lambda_node") %in% names(bo)
		))
		expect_gte(bo$critical_value, bo$pointwise_critical_value - 1e-8)
		expect_lte(bo$critical_value, bo$bonferroni_critical_value + 1e-8)
	}
})

test_that("gls = FALSE high-dim bootstrap band is deterministic at a fixed seed", {
	a <- simultaneousCIs(
		hd_nogls,
		family = "event_study",
		method = "bootstrap",
		B = 300,
		seed = 7
	)
	b <- simultaneousCIs(
		hd_nogls,
		family = "event_study",
		method = "bootstrap",
		B = 300,
		seed = 7
	)
	expect_equal(a$critical_value, b$critical_value)
	expect_equal(a$ci$estimate, b$ci$estimate)
})

test_that("gls = FALSE high-dim band center matches debiasedATT() on the overall ATT (#303 cross-check)", {
	G <- length(hd_nogls$cohort_probs)
	Tt <- hd_nogls$T
	nt <- length(hd_nogls$treat_inds)
	sizes <- (Tt - 1):(Tt - G)
	cohort_of_treat <- rep(seq_len(G), times = sizes)
	a_beta <- numeric(nt)
	for (g in seq_len(G)) {
		idx <- which(cohort_of_treat == g)
		a_beta[idx] <- hd_nogls$cohort_probs[g] / length(idx)
	}
	sc <- simultaneousCIs(
		hd_nogls,
		family = "custom",
		contrasts = matrix(a_beta, nrow = 1),
		method = "bootstrap",
		B = 100,
		seed = 1
	)
	expect_identical(sc$regime, "high-dimensional")
	db <- debiasedATT(hd_nogls)
	expect_equal(sc$ci$estimate, db$att, tolerance = 1e-9)

	# Direct theta-space `a_att` and `lambda_node_default()` pin bypassing
	# `.build_att_theta_direction()` and `.resolve_highdim_lambda_c()`.
	X <- hd_nogls$internal$X_final
	p <- ncol(X)
	first_inds <- fetwfe:::.resolve_cohort_offsets_and_first_inds(
		hd_nogls,
		G = G,
		T = Tt
	)$first_inds
	a_beta_full <- numeric(p)
	a_beta_full[hd_nogls$treat_inds] <- a_beta
	A_ref <- genFullInvFusionTransformMat(
		first_inds = first_inds,
		T = Tt,
		G = G,
		d = hd_nogls$d,
		num_treats = nt,
		fusion_structure = hd_nogls$fusion_structure,
		d_inv_treat = hd_nogls$internal$d_inv_treat
	)
	a_att_ref <- as.numeric(crossprod(A_ref, a_beta_full))
	ln_ref <- fetwfe:::lambda_node_default(
		p = p,
		N = nrow(X) / Tt,
		const = 1.0,
		scale = max(abs(a_att_ref))
	)
	expect_identical(sc$lambda_c, 1.0)
	expect_identical(db$lambda_c, 1.0)
	expect_identical(sc$lambda_c_selection, "fixed")
	expect_identical(db$lambda_c_selection, "fixed")
	expect_null(sc$lambda_cv)
	expect_null(db$lambda_cv)
	expect_equal(sc$lambda_node, ln_ref, tolerance = 1e-12)
	expect_equal(db$lambda_node, ln_ref, tolerance = 1e-12)
})

test_that("method = 'analytic' on a gls = FALSE fit still errors cleanly (not a cryptic NA crash)", {
	for (fam in c("cohort", "event_study")) {
		expect_error(
			simultaneousCIs(hd_nogls, family = fam, method = "analytic"),
			"calc_ses = FALSE"
		)
	}
})

test_that("a fixed-p gls = FALSE fit still errors for the bootstrap band", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	dat <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	dat$indep_counts <- NA
	fp_nogls <- fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE,
		gls = FALSE
	)
	expect_lt(ncol(fp_nogls$internal$X_final), nrow(fp_nogls$internal$X_final))
	expect_false(isTRUE(fp_nogls$internal$calc_ses))
	expect_error(
		simultaneousCIs(fp_nogls, family = "cohort", method = "bootstrap"),
		"calc_ses = FALSE"
	)
})
