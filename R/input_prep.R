# Input validation, design-matrix prep, and cohort-probability helpers run
# before the GLS step (see R/gls_machinery.R).

#' @title Validate that `in_sample_counts` is fully named with unique names
#' @description Shared check for `prep_for_etwfe_core()` and
#'   `check_etwfe_core_inputs()`.
#' @param in_sample_counts Named cohort count vector to validate.
#' @return `invisible(NULL)`; stops if names are missing or non-unique.
#' @keywords internal
#' @noRd
.validate_in_sample_counts_named_unique <- function(in_sample_counts) {
	nm <- names(in_sample_counts)
	if (
		length(nm) != length(in_sample_counts) ||
			length(nm) != length(unique(nm))
	) {
		stop(
			"in_sample_counts must have all unique named entries (with names corresponding to the names of each cohort)",
			call. = FALSE
		)
	}
	invisible(NULL)
}

#' @title Prepare Transformed Design Matrix and Response for ETWFE Regression
#'
#' @description
#' Prepares matrix/vector inputs for the bridge/OLS fitting cores: optional
#' variance-component estimation and GLS whitening (when `gls = TRUE`), optional
#' `twfeCovs` column collapse, column scaling, optional ridge-row augmentation,
#' and cohort probability estimation.
#'
#' @param verbose Logical; print timing info (default `FALSE`).
#' @param sig_eps_sq,sig_eps_c_sq Numeric variance components or `NA` (estimated
#'   via `estOmegaSqrtInv()` when `gls = TRUE`).
#' @param y Numeric centered response vector (length `N * T`).
#' @param X_ints,X_mod Numeric `NT x p` original and (for FETWFE) transformed
#'   design matrices.
#' @param N,T,G,d,p,num_treats Integers; panel and design dimensions.
#' @param add_ridge Logical; append L2 ridge rows on the original coefficient
#'   scale (default `FALSE`).
#' @param first_inds Integer vector (length `G`); 1-based starting column
#'   indices per cohort inside the treatment block.
#' @param in_sample_counts Integer vector of estimation-sample cohort counts.
#' @param indep_count_data_available Logical; whether `indep_counts` is supplied.
#' @param indep_counts Optional independent-sample cohort counts (default `NA`).
#' @param is_fetwfe Logical; whether a fusion transform was applied upstream
#'   (affects ridge-row basis). Required (no default) so all four callers
#'   (`fetwfe_core`, `etwfe_core`, `betwfe_core`, `twfeCovs_core`) pass it
#'   explicitly (the prior `TRUE` default caused #74 on BETWFE).
#' @param is_twfe_covs Logical; collapse design for `twfeCovs()` (default
#'   `FALSE`).
#' @param fusion_structure Character; `"cohort"` (default) or `"event_study"`,
#'   forwarded to `.append_ridge_rows()`.
#' @param d_inv_treat Optional `num_treats x num_treats` inverted user
#'   `fusion_matrix` (`solve(fusion_matrix)`), forwarded to
#'   `.append_ridge_rows()`. Default `NULL`.
#' @param gls Logical; if `FALSE`, skip variance estimation and GLS whitening.
#'
#' @return List with `X_final_scaled`, `X_final`, `y_final`, `scale_center`,
#'   `scale_scale`, `cohort_probs`, `cohort_probs_overall`,
#'   `indep_cohort_probs`, `indep_cohort_probs_overall`, `sig_eps_sq`,
#'   `sig_eps_c_sq`, `lambda_ridge`, and `twfe_covs_treat_inds` (`NULL` except
#'   for `twfeCovs`).
#' @keywords internal
#' @noRd
prep_for_etwfe_regression <- function(
	verbose,
	sig_eps_sq,
	sig_eps_c_sq,
	y,
	X_ints,
	X_mod,
	N,
	T,
	G,
	d,
	p,
	num_treats,
	add_ridge,
	first_inds,
	in_sample_counts,
	indep_count_data_available,
	indep_counts = NA,
	is_fetwfe,
	is_twfe_covs = FALSE,
	fusion_structure = "cohort",
	d_inv_treat = NULL,
	gls = TRUE
) {
	if (gls) {
		# REML inside `estOmegaSqrtInv()` stops at `p >= N(T - 1)`, which is
		# why `gls = FALSE` exists for the high-dimensional path.
		gls_res <- .estimate_variance_and_gls(
			y = y,
			X_ints = X_ints,
			X_mod = X_mod,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			N = N,
			T = T,
			p = p,
			verbose = verbose
		)
		y_final <- gls_res$y_gls
		X_final <- gls_res$X_gls
		sig_eps_sq <- gls_res$sig_eps_sq
		sig_eps_c_sq <- gls_res$sig_eps_c_sq
	} else {
		# High-dimensional (`p >= NT`) path: skip whitening and variance
		# estimation (`debiasedATT()`'s cluster-robust sandwich SE needs no
		# Omega; `calc_ses` is forced FALSE in `fetwfe_core()`).
		y_final <- as.numeric(y)
		X_final <- X_mod
		sig_eps_sq <- NA_real_
		sig_eps_c_sq <- NA_real_
	}

	# Non-NULL only on the twfeCovs collapse path.
	twfe_covs_treat_inds <- NULL
	if (is_twfe_covs) {
		coll <- .collapse_design_for_twfe_covs(
			X_gls = X_final,
			N = N,
			T = T,
			G = G,
			d = d,
			num_treats = num_treats,
			first_inds = first_inds
		)
		X_final <- coll$X_collapsed
		p <- coll$p_short
		twfe_covs_treat_inds <- coll$treat_inds
	}

	X_final_scaled <- my_scale(X_final)
	stopifnot(ncol(X_final_scaled) == p)
	scale_center <- attr(X_final_scaled, "scaled:center")
	scale_scale <- attr(X_final_scaled, "scaled:scale")

	ridge <- .append_ridge_rows(
		X_scaled = X_final_scaled,
		y_gls = y_final,
		p = p,
		add_ridge = add_ridge,
		is_fetwfe = is_fetwfe,
		first_inds = first_inds,
		T = T,
		G = G,
		d = d,
		num_treats = num_treats,
		N = N,
		fusion_structure = fusion_structure,
		d_inv_treat = d_inv_treat
	)
	X_final_scaled <- ridge$X_scaled
	y_final <- ridge$y_final
	lambda_ridge <- ridge$lambda_ridge

	probs <- .compute_cohort_probs(
		in_sample_counts = in_sample_counts,
		indep_counts = indep_counts,
		N = N,
		G = G,
		indep_count_data_available = indep_count_data_available
	)

	list(
		X_final_scaled = X_final_scaled,
		X_final = X_final,
		y_final = y_final,
		scale_center = scale_center,
		scale_scale = scale_scale,
		cohort_probs = probs$cohort_probs,
		cohort_probs_overall = probs$cohort_probs_overall,
		indep_cohort_probs = probs$indep_cohort_probs,
		indep_cohort_probs_overall = probs$indep_cohort_probs_overall,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		lambda_ridge = lambda_ridge,
		twfe_covs_treat_inds = twfe_covs_treat_inds
	)
}


#' Prepare Data & Design Matrix for ETWFE/TWFE Workflows
#'
#' @description
#' Subsets `pdata` to required columns, calls `prepXints()` to build `X_ints`
#' and `y`, and validates cohort counts (`G >= 1`, never-treated units present,
#' unique cohort names, and `indep_counts` consistency when provided).
#'
#' @param pdata Panel `data.frame` in long (unit x time) format.
#' @param response,time_var,unit_var,treatment Character column names in `pdata`.
#' @param covs Character vector of covariate column names (may be empty).
#' @param verbose Logical; print progress messages.
#' @param indep_count_data_available Logical; whether `indep_counts` is supplied.
#' @param indep_counts Optional length-`(1 + G)` integer vector of independent
#'   cohort counts.
#'
#' @return Named list with `pdata`, `covs`, `X_ints`, `y`, `y_mean` (retained
#'   for `augment()`), `N`, `T`, `d`, `p`, `in_sample_counts`, `num_treats`,
#'   `first_inds`, `first_year`, and `G`.
#'
#' @keywords internal
#' @noRd
prep_for_etwfe_core <- function(
	pdata,
	response,
	time_var,
	unit_var,
	treatment,
	covs,
	verbose,
	indep_count_data_available,
	indep_counts
) {
	pdata <- pdata[, c(response, time_var, unit_var, treatment, covs)]

	res <- prepXints(
		data = pdata,
		time_var = time_var,
		unit_var = unit_var,
		treatment = treatment,
		covs = covs,
		response = response,
		verbose = verbose
	)

	pdata <- res$pdata
	covs <- res$covs
	X_ints <- res$X_ints
	y <- res$y
	y_mean <- res$y_mean
	N <- res$N
	T <- res$T
	d <- res$d
	p <- res$p
	in_sample_counts <- res$in_sample_counts
	num_treats <- res$num_treats
	first_inds <- res$first_inds
	first_year <- res$first_year

	rm(res)

	G <- length(in_sample_counts) - 1
	stopifnot(G <= T - 1)
	if (G < 1) {
		stop(
			"No treated cohorts detected in data. fetwfe, etwfe, betwfe, and twfeCovs require at least one treated cohort (one cohort of units that adopt treatment, plus never-treated units)."
		)
	}
	stopifnot(N >= G + 1)
	stopifnot(sum(in_sample_counts) == N)
	stopifnot(all(in_sample_counts >= 0))
	stopifnot(is.integer(in_sample_counts))
	if (in_sample_counts[1] == 0) {
		stop(
			"No never-treated units detected in data to fit model; estimating treatment effects is not possible"
		)
	}
	.validate_in_sample_counts_named_unique(in_sample_counts)
	if (indep_count_data_available) {
		if (sum(indep_counts) != N) {
			stop(
				"Number of units in independent cohort count data does not equal number of units in data to be used to fit model."
			)
		}
		if (length(indep_counts) != length(in_sample_counts)) {
			stop(
				"Number of counts in independent counts does not match number of cohorts in data to be used to fit model."
			)
		}
	}

	return(list(
		pdata = pdata,
		covs = covs,
		X_ints = X_ints,
		y = y,
		y_mean = y_mean,
		N = N,
		T = T,
		d = d,
		p = p,
		in_sample_counts = in_sample_counts,
		num_treats = num_treats,
		first_inds = first_inds,
		first_year = first_year,
		G = G
	))
}

#' @title Collapse the twfeCovs design matrix
#' @description Drop treatment-effect interaction columns and the
#'   covariate-by-time / covariate-by-cohort interaction columns, then
#'   collapse the per-cohort treatment dummies into one column per
#'   cohort. Called from the orchestrator only when
#'   `is_twfe_covs = TRUE`.
#' @param X_gls Numeric matrix; GLS-transformed design.
#' @param N,T,G,d Integers; units, time periods, treated cohorts,
#'   covariates.
#' @param num_treats Integer; treatment-column count in the pre-collapse
#'   design.
#' @param first_inds Integer vector; first-index-within-cohort offsets.
#' @return List with `X_collapsed` (post-collapse design), `p_short`
#'   (column count `= G + T - 1 + d + G`), and `treat_inds` (indices of the
#'   trailing G treatment columns in `X_collapsed`). `treat_inds` is the single
#'   source of truth for the collapsed-design treatment-column layout, consumed
#'   by `.ols_estimator_core()` rather than re-derived there (#337).
#' @keywords internal
#' @noRd
.collapse_design_for_twfe_covs <- function(
	X_gls,
	N,
	T,
	G,
	d,
	num_treats,
	first_inds
) {
	stopifnot(nrow(X_gls) == N * T)

	# Use `.base_cols()` and `getTreatInds()` rather than inline column-count
	# formulas so the pre-collapse layout stays in sync with the etwfe path.
	X <- X_gls[, 1:(.base_cols(G, T, d) + num_treats)]

	treat_inds <- getTreatInds(G = G, T = T, d = d, num_treats = num_treats)
	stopifnot(length(treat_inds) == num_treats)

	X <- X[, c(1:(G + T - 1 + d), treat_inds)]
	stopifnot(nrow(X) == N * T)

	treat_inds_mat <- matrix(as.numeric(NA), nrow = N * T, ncol = G)
	for (g in 1:G) {
		inds_g <- .cohort_block_inds(g, G, first_inds, num_treats)
		cols_g <- G + T - 1 + d + inds_g
		treat_inds_mat[, g] <- rowSums(X[, cols_g, drop = FALSE])
	}
	stopifnot(all(!is.na(treat_inds_mat)))

	# Return `treat_inds` from actual placement (trailing G columns) as the
	# single source of truth for `.ols_estimator_core()`.
	n_non_treat <- G + T - 1 + d
	X_collapsed <- cbind(X[, 1:n_non_treat], treat_inds_mat)

	p_short <- ncol(X_collapsed)
	treat_inds_collapsed <- (n_non_treat + 1):p_short

	stopifnot(p_short == n_non_treat + G)

	list(
		X_collapsed = X_collapsed,
		p_short = p_short,
		treat_inds = treat_inds_collapsed
	)
}

#' @title Compute in-sample (and optionally independent) cohort probabilities
#' @description Convert raw cohort counts into two normalizations:
#'   within-treated (`cohort_probs`, sums to 1) and overall
#'   (`cohort_probs_overall`, equals `count_g / N`). If
#'   `indep_count_data_available = TRUE`, do the same for `indep_counts`;
#'   otherwise the indep-side outputs are NA.
#' @param in_sample_counts Integer vector of length `G + 1`; counts of
#'   never-treated + treated cohorts in the working panel.
#' @param indep_counts Integer vector of length `G + 1` or NA;
#'   independent-sample counts.
#' @param N Integer; total units.
#' @param G Integer; treated cohorts.
#' @param indep_count_data_available Logical.
#' @return List with `cohort_probs`, `cohort_probs_overall`,
#'   `indep_cohort_probs`, `indep_cohort_probs_overall`.
#' @keywords internal
#' @noRd
.compute_cohort_probs <- function(
	in_sample_counts,
	indep_counts,
	N,
	G,
	indep_count_data_available
) {
	cohort_probs <- in_sample_counts[2:(G + 1)] /
		sum(in_sample_counts[2:(G + 1)])

	stopifnot(all(!is.na(cohort_probs)))
	stopifnot(all(cohort_probs >= 0))
	stopifnot(all(cohort_probs <= 1))
	stopifnot(length(cohort_probs) == G)
	stopifnot(abs(sum(cohort_probs) - 1) < 1e-6)

	cohort_probs_overall <- in_sample_counts[2:(G + 1)] / N

	stopifnot(
		abs(1 - sum(cohort_probs_overall) - in_sample_counts[1] / N) < 1e-6
	)

	if (indep_count_data_available) {
		indep_cohort_probs <- indep_counts[2:(G + 1)] /
			sum(indep_counts[2:(G + 1)])

		stopifnot(all(!is.na(indep_cohort_probs)))
		stopifnot(all(indep_cohort_probs >= 0))
		stopifnot(all(indep_cohort_probs <= 1))
		stopifnot(length(indep_cohort_probs) == G)
		stopifnot(abs(sum(indep_cohort_probs) - 1) < 1e-6)

		indep_cohort_probs_overall <- indep_counts[2:(G + 1)] / N

		stopifnot(
			abs(
				1 -
					sum(indep_cohort_probs_overall) -
					indep_counts[1] / N
			) <
				1e-6
		)
	} else {
		indep_cohort_probs <- NA
		indep_cohort_probs_overall <- NA
	}

	list(
		cohort_probs = cohort_probs,
		cohort_probs_overall = cohort_probs_overall,
		indep_cohort_probs = indep_cohort_probs,
		indep_cohort_probs_overall = indep_cohort_probs_overall
	)
}

#' @title Validate Inputs for the ETWFE Core Estimator
#'
#' @description
#' Validates dimensions, variance components (Section 2 of Faletto 2025),
#' cohort counts, `indep_counts`, `alpha`, and flags for the core estimators,
#' returning derived cohort metadata.
#'
#' @param in_sample_counts Named integer vector (length `G + 1`; never-treated
#'   first) of cohort counts with unique names.
#' @param N,T Integers; unique units and time periods (`>= 2`).
#' @param sig_eps_sq,sig_eps_c_sq Numeric variance components or `NA`.
#' @param indep_counts Optional length-`(G + 1)` integer vector or `NA`.
#' @param verbose,add_ridge Logical flags.
#' @param alpha Numeric significance level in `(0, 1)`.
#'
#' @return List with `G`, `c_names`, and `indep_count_data_available`.
#' @keywords internal
#' @noRd
check_etwfe_core_inputs <- function(
	in_sample_counts,
	N,
	T,
	sig_eps_sq,
	sig_eps_c_sq,
	indep_counts,
	verbose,
	alpha,
	add_ridge
) {
	G <- length(in_sample_counts) - 1

	c_names <- names(in_sample_counts)[2:(G + 1)]

	stopifnot(N >= 2)

	stopifnot(T >= 2)

	if (any(!is.na(sig_eps_sq))) {
		stopifnot(is.numeric(sig_eps_sq) | is.integer(sig_eps_sq))
		stopifnot(length(sig_eps_sq) == 1)
		# `> 0` (not `>= 0`): `sig_eps_sq = 0` makes GLS `1 / sqrt(sig_eps_sq)`
		# non-finite (matches `.collect_etwfe_input_violations()`; `sig_eps_c_sq`
		# correctly still allows `0`, i.e., no unit-level effects).
		stopifnot(sig_eps_sq > 0)
	}

	if (any(!is.na(sig_eps_c_sq))) {
		stopifnot(is.numeric(sig_eps_c_sq) | is.integer(sig_eps_c_sq))
		stopifnot(length(sig_eps_c_sq) == 1)
		stopifnot(sig_eps_c_sq >= 0)
	}

	stopifnot(sum(in_sample_counts) == N)
	stopifnot(all(in_sample_counts >= 0))
	if (in_sample_counts[1] == 0) {
		stop(
			"No never-treated units detected in data to fit model; estimating treatment effects is not possible"
		)
	}
	.validate_in_sample_counts_named_unique(in_sample_counts)

	# Mirror `prep_for_etwfe_core()`'s message so whichever validator fires
	# first emits actionable text rather than `stopifnot()`.
	if (G < 1) {
		stop(
			"No treated cohorts detected in data. fetwfe, etwfe, betwfe, and twfeCovs require at least one treated cohort (one cohort of units that adopt treatment, plus never-treated units)."
		)
	}
	stopifnot(G <= T - 1)

	indep_count_data_available <- FALSE
	if (any(!is.na(indep_counts))) {
		if (sum(indep_counts) != N) {
			stop(
				"Number of units in independent cohort count data does not equal number of units in data to be used to fit model."
			)
		}
		if (length(indep_counts) != length(in_sample_counts)) {
			stop(
				"Number of counts in independent counts does not match number of cohorts in data to be used to fit model."
			)
		}
		if (any(indep_counts <= 0)) {
			stop(
				"At least one cohort in the independent count data has 0 members"
			)
		}
		indep_count_data_available <- TRUE
	}

	stopifnot(is.logical(verbose))
	stopifnot(length(verbose) == 1)

	stopifnot(is.numeric(alpha))
	stopifnot(length(alpha) == 1)
	stopifnot(alpha > 0)
	stopifnot(alpha < 1)

	stopifnot(is.logical(add_ridge))
	stopifnot(length(add_ridge) == 1)

	return(list(
		G = G,
		c_names = c_names,
		indep_count_data_available = indep_count_data_available
	))
}
