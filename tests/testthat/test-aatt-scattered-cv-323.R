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
})
