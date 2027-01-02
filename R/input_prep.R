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
#' @param add_ridge Logical; append L2 ridge rows on the standardized un-fused
#'   coefficient scale (default `FALSE`).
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
			X_ints = .remove_covariate_levels(X_ints, G = G, T = T, d = d),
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

	scale_beta <- NULL
	if (isTRUE(add_ridge) && isTRUE(is_fetwfe)) {
		X_beta_gls <- if (gls) {
			.gls_whiten_matrix(
				X_ints,
				sig_eps_sq = sig_eps_sq,
				sig_eps_c_sq = sig_eps_c_sq,
				N = N,
				T = T
			)
		} else {
			X_ints
		}
		n_beta <- nrow(X_beta_gls)
		X_beta_c <- sweep(X_beta_gls, 2L, colMeans(X_beta_gls), "-")
		scale_beta <- sqrt(colSums(X_beta_c^2) / (n_beta - 1))
		col_rms_beta <- sqrt(colSums(X_beta_gls^2) / n_beta)
		scale_beta[scale_beta <= 1e-12 * col_rms_beta] <- 0
	}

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
		d_inv_treat = d_inv_treat,
		scale_beta = scale_beta,
		scale_theta = scale_scale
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
		stopifnot(is.finite(sig_eps_sq), sig_eps_sq > 0)
	}

	if (any(!is.na(sig_eps_c_sq))) {
		stopifnot(is.numeric(sig_eps_c_sq) | is.integer(sig_eps_c_sq))
		stopifnot(length(sig_eps_c_sq) == 1)
		stopifnot(is.finite(sig_eps_c_sq), sig_eps_c_sq >= 0)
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

#' Cap a violation vector at `max_show` entries plus `"... and N more"`.
#' @keywords internal
#' @noRd
.truncate_violations <- function(xs, max_show = 20L) {
	if (length(xs) <= max_show) {
		return(xs)
	}
	c(
		xs[seq_len(max_show)],
		paste0("... and ", length(xs) - max_show, " more")
	)
}

#' Collect per-argument input violations without stopping on the first failure
#' (cascade within an argument's checks, collect independently across arguments).
#' Coerces `tbl_df` `pdata` to a plain `data.frame`.
#' @keywords internal
#' @noRd
.collect_etwfe_input_violations <- function(
	pdata,
	time_var,
	unit_var,
	treatment,
	response,
	covs = c(),
	indep_counts = NA,
	sig_eps_sq = NA,
	sig_eps_c_sq = NA,
	verbose = FALSE,
	alpha = 0.05,
	add_ridge = FALSE
) {
	violations <- character(0)

	pdata_ok <- is.data.frame(pdata)
	if (!pdata_ok) {
		violations <- c(
			violations,
			sprintf(
				"pdata must be a data frame; got %s",
				paste(class(pdata), collapse = "/")
			)
		)
	} else {
		if ("tbl_df" %in% class(pdata)) {
			pdata <- as.data.frame(pdata)
		}
		if (nrow(pdata) < 4) {
			violations <- c(
				violations,
				sprintf(
					"pdata must have at least 4 rows (2 units at 2 times); got %d",
					nrow(pdata)
				)
			)
		}
	}

	if (!is.character(time_var) || length(time_var) != 1) {
		violations <- c(
			violations,
			sprintf(
				"time_var must be a single character string; got %s (length %d)",
				paste(class(time_var), collapse = "/"),
				length(time_var)
			)
		)
	} else if (pdata_ok && !(time_var %in% colnames(pdata))) {
		violations <- c(
			violations,
			sprintf(
				"time_var = '%s' is not a column in pdata; columns are: %s",
				time_var,
				paste(colnames(pdata), collapse = ", ")
			)
		)
	} else if (pdata_ok && !is.integer(pdata[[time_var]])) {
		violations <- c(
			violations,
			sprintf(
				"the time_var column '%s' must be integer; got %s",
				time_var,
				paste(class(pdata[[time_var]]), collapse = "/")
			)
		)
	} else if (pdata_ok && anyNA(pdata[[time_var]])) {
		violations <- c(
			violations,
			sprintf(
				"the time_var column '%s' must not contain missing (NA) values",
				time_var
			)
		)
	}

	if (!is.character(unit_var) || length(unit_var) != 1) {
		violations <- c(
			violations,
			sprintf(
				"unit_var must be a single character string; got %s (length %d)",
				paste(class(unit_var), collapse = "/"),
				length(unit_var)
			)
		)
	} else if (pdata_ok && !(unit_var %in% colnames(pdata))) {
		violations <- c(
			violations,
			sprintf(
				"unit_var = '%s' is not a column in pdata; columns are: %s",
				unit_var,
				paste(colnames(pdata), collapse = ", ")
			)
		)
	} else if (pdata_ok && !is.character(pdata[[unit_var]])) {
		violations <- c(
			violations,
			sprintf(
				"the unit_var column '%s' must be character; got %s",
				unit_var,
				paste(class(pdata[[unit_var]]), collapse = "/")
			)
		)
	}

	if (!is.character(treatment) || length(treatment) != 1) {
		violations <- c(
			violations,
			sprintf(
				"treatment must be a single character string; got %s (length %d)",
				paste(class(treatment), collapse = "/"),
				length(treatment)
			)
		)
	} else if (pdata_ok && !(treatment %in% colnames(pdata))) {
		violations <- c(
			violations,
			sprintf(
				"treatment = '%s' is not a column in pdata; columns are: %s",
				treatment,
				paste(colnames(pdata), collapse = ", ")
			)
		)
	} else if (pdata_ok && !is.integer(pdata[[treatment]])) {
		violations <- c(
			violations,
			sprintf(
				"the treatment column '%s' must be integer; got %s",
				treatment,
				paste(class(pdata[[treatment]]), collapse = "/")
			)
		)
	} else if (pdata_ok && !all(pdata[, treatment] %in% c(0, 1))) {
		bad_vals <- unique(pdata[, treatment][
			!(pdata[, treatment] %in% c(0, 1))
		])
		violations <- c(
			violations,
			sprintf(
				"the treatment column '%s' must contain only 0/1; saw other value(s): %s",
				treatment,
				paste(utils::head(bad_vals, 5), collapse = ", ")
			)
		)
	}

	if (length(covs) > 0) {
		if (!is.character(covs)) {
			violations <- c(
				violations,
				sprintf(
					"covs must be a character vector of column names; got %s",
					paste(class(covs), collapse = "/")
				)
			)
		} else if (pdata_ok && !all(covs %in% colnames(pdata))) {
			missing_covs <- covs[!(covs %in% colnames(pdata))]
			violations <- c(
				violations,
				sprintf(
					"covs contains name(s) not in pdata: %s",
					paste(missing_covs, collapse = ", ")
				)
			)
		} else if (pdata_ok) {
			bad_cov_types <- character(0)
			for (cov in covs) {
				if (
					!(is.numeric(pdata[[cov]]) ||
						is.integer(pdata[[cov]]) ||
						is.factor(pdata[[cov]]))
				) {
					bad_cov_types <- c(
						bad_cov_types,
						sprintf(
							"'%s' (%s)",
							cov,
							paste(class(pdata[[cov]]), collapse = "/")
						)
					)
				}
			}
			if (length(bad_cov_types) > 0) {
				violations <- c(
					violations,
					sprintf(
						"each cov column must be numeric, integer, or factor; offending column(s): %s",
						paste(bad_cov_types, collapse = ", ")
					)
				)
			}
		}
	}

	if (is.character(covs)) {
		reused <- intersect(covs, c(response, treatment, time_var, unit_var))
		if (length(reused) > 0) {
			violations <- c(
				violations,
				sprintf(
					"covs must not contain the response, treatment, time_var, or unit_var column; got: %s",
					paste(reused, collapse = ", ")
				)
			)
		}
		if (anyDuplicated(covs)) {
			violations <- c(
				violations,
				sprintf(
					"covs must not repeat a name; repeated: %s",
					paste(unique(covs[duplicated(covs)]), collapse = ", ")
				)
			)
		}
	}

	if (!is.character(response) || length(response) != 1) {
		violations <- c(
			violations,
			sprintf(
				"response must be a single character string; got %s (length %d)",
				paste(class(response), collapse = "/"),
				length(response)
			)
		)
	} else if (pdata_ok && !(response %in% colnames(pdata))) {
		violations <- c(
			violations,
			sprintf(
				"response = '%s' is not a column in pdata; columns are: %s",
				response,
				paste(colnames(pdata), collapse = ", ")
			)
		)
	} else if (
		pdata_ok &&
			!(is.numeric(pdata[[response]]) || is.integer(pdata[[response]]))
	) {
		violations <- c(
			violations,
			sprintf(
				"the response column '%s' must be numeric or integer; got %s",
				response,
				paste(class(pdata[[response]]), collapse = "/")
			)
		)
	} else if (pdata_ok && anyNA(pdata[[response]])) {
		violations <- c(
			violations,
			sprintf(
				"the response column '%s' must not contain missing (NA) values",
				response
			)
		)
	} else if (pdata_ok && any(is.infinite(pdata[[response]]))) {
		violations <- c(
			violations,
			sprintf(
				"the response column '%s' must not contain infinite (Inf or -Inf) values",
				response
			)
		)
	} else if (pdata_ok && length(unique(pdata[[response]])) == 1L) {
		violations <- c(
			violations,
			sprintf(
				"the response column '%s' must not be constant",
				response
			)
		)
	}

	indep_count_data_available <- FALSE
	if (any(!is.na(indep_counts))) {
		if (!is.integer(indep_counts)) {
			violations <- c(
				violations,
				sprintf(
					"indep_counts must be an integer vector; got %s",
					paste(class(indep_counts), collapse = "/")
				)
			)
		} else if (anyNA(indep_counts)) {
			violations <- c(
				violations,
				"indep_counts must not contain missing (NA) values"
			)
		} else if (any(indep_counts <= 0)) {
			violations <- c(
				violations,
				"At least one cohort in the independent count data has 0 members"
			)
		} else {
			indep_count_data_available <- TRUE
		}
	}

	if (any(!is.na(sig_eps_sq))) {
		if (!(is.numeric(sig_eps_sq) || is.integer(sig_eps_sq))) {
			violations <- c(
				violations,
				sprintf(
					"sig_eps_sq must be numeric or integer; got %s",
					paste(class(sig_eps_sq), collapse = "/")
				)
			)
		} else if (length(sig_eps_sq) != 1) {
			violations <- c(
				violations,
				sprintf(
					"sig_eps_sq must be a single value; got length %d",
					length(sig_eps_sq)
				)
			)
		} else if (sig_eps_sq <= 0) {
			violations <- c(
				violations,
				sprintf(
					paste0(
						"sig_eps_sq must be positive (strictly greater than 0); ",
						"got %s. A value of 0 makes the GLS transform ",
						"1 / sqrt(sig_eps_sq) non-finite (#185 SB2)."
					),
					format(sig_eps_sq)
				)
			)
		} else if (!is.finite(sig_eps_sq)) {
			violations <- c(
				violations,
				"sig_eps_sq must be finite; got Inf"
			)
		}
	}

	if (any(!is.na(sig_eps_c_sq))) {
		if (!(is.numeric(sig_eps_c_sq) || is.integer(sig_eps_c_sq))) {
			violations <- c(
				violations,
				sprintf(
					"sig_eps_c_sq must be numeric or integer; got %s",
					paste(class(sig_eps_c_sq), collapse = "/")
				)
			)
		} else if (length(sig_eps_c_sq) != 1) {
			violations <- c(
				violations,
				sprintf(
					"sig_eps_c_sq must be a single value; got length %d",
					length(sig_eps_c_sq)
				)
			)
		} else if (sig_eps_c_sq < 0) {
			violations <- c(
				violations,
				sprintf(
					"sig_eps_c_sq must be non-negative; got %s",
					format(sig_eps_c_sq)
				)
			)
		} else if (!is.finite(sig_eps_c_sq)) {
			violations <- c(
				violations,
				"sig_eps_c_sq must be finite; got Inf"
			)
		}
	}

	if (!is.logical(verbose) || length(verbose) != 1) {
		violations <- c(
			violations,
			sprintf(
				"verbose must be a single logical (TRUE or FALSE); got %s (length %d)",
				paste(class(verbose), collapse = "/"),
				length(verbose)
			)
		)
	}

	# Warn on alpha > 0.5 only when alpha itself is valid.
	alpha_valid <- FALSE
	if (!is.numeric(alpha) || length(alpha) != 1) {
		violations <- c(
			violations,
			sprintf(
				"alpha must be a single numeric; got %s (length %d)",
				paste(class(alpha), collapse = "/"),
				length(alpha)
			)
		)
	} else if (!(alpha > 0 && alpha < 1)) {
		violations <- c(
			violations,
			sprintf(
				"alpha must be in (0, 1); got %s",
				format(alpha)
			)
		)
	} else {
		alpha_valid <- TRUE
	}
	if (alpha_valid && alpha > 0.5) {
		warning(
			"Provided alpha > 0.5; are you sure you didn't mean to enter a smaller alpha? The confidence level will be 1 - alpha."
		)
	}

	if (!is.logical(add_ridge) || length(add_ridge) != 1) {
		violations <- c(
			violations,
			sprintf(
				"add_ridge must be a single logical (TRUE or FALSE); got %s (length %d)",
				paste(class(add_ridge), collapse = "/"),
				length(add_ridge)
			)
		)
	}

	list(
		violations = violations,
		pdata = pdata,
		indep_count_data_available = indep_count_data_available
	)
}

#' Format per-argument violations into a single multi-line `stop()` message.
#' @keywords internal
#' @noRd
.format_input_violations <- function(violations) {
	paste0(
		"Invalid inputs:\n  - ",
		paste(violations, collapse = "\n  - ")
	)
}

#' Auto-truncate a panel with no never-treated units by dropping periods at or
#' after the latest cohort's adoption time (or error if
#' `allow_no_never_treated = FALSE` or truncation leaves `< 2` periods or `< 1`
#' treated cohort). Assumes absorbing treatment; violations in dropped periods
#' are not seen by `idCohorts()`.
#' @keywords internal
#' @noRd
.truncate_if_no_never_treated <- function(
	pdata,
	time_var,
	unit_var,
	treat_var,
	allow_no_never_treated = TRUE
) {
	stopifnot(is.logical(allow_no_never_treated))
	stopifnot(length(allow_no_never_treated) == 1)
	stopifnot(!is.na(allow_no_never_treated))

	treated_any <- tapply(
		pdata[[treat_var]],
		pdata[[unit_var]],
		function(x) any(x == 1)
	)
	if (any(!treated_any)) {
		return(pdata)
	}

	if (!isTRUE(allow_no_never_treated)) {
		stop(
			"No never-treated units detected in data to fit model; ",
			"estimating treatment effects is not possible. Set ",
			"`allow_no_never_treated = TRUE` to enable automatic panel ",
			"truncation, which drops time periods at and after the latest ",
			"cohort's start time so the latest-cohort units become the ",
			"never-treated comparison group."
		)
	}

	unit_first_treat <- tapply(
		seq_len(nrow(pdata)),
		pdata[[unit_var]],
		function(idx) {
			treated_rows <- idx[pdata[[treat_var]][idx] == 1]
			min(pdata[[time_var]][treated_rows])
		}
	)
	r_max <- max(unit_first_treat)
	times_sorted <- sort(unique(pdata[[time_var]]))

	# All units treated in period 1: defer to idCohorts()'s clearer error.
	if (r_max <= times_sorted[1]) {
		return(pdata)
	}

	retained_times <- times_sorted[times_sorted < r_max]
	dropped_times <- times_sorted[times_sorted >= r_max]

	if (length(retained_times) < 2) {
		stop(
			"Cannot estimate treatment effects: panel has no never-treated ",
			"units, and truncating to the largest sub-panel where any ",
			"units are still untreated would leave only ",
			length(retained_times),
			" time period(s) (need at least 2)."
		)
	}

	retained_cohorts <- setdiff(unique(unit_first_treat), r_max)
	if (length(retained_cohorts) < 1) {
		stop(
			"Cannot estimate treatment effects: panel has no never-treated ",
			"units, and the truncated panel would have only ",
			length(retained_cohorts),
			" treated cohort(s). FETWFE/ETWFE/BETWFE/twfeCovs each require ",
			"at least 1 treated cohort."
		)
	}

	truncated <- pdata[pdata[[time_var]] %in% retained_times, , drop = FALSE]
	warning(
		"No never-treated units in input data; auto-truncated panel by ",
		"dropping time periods at or after ",
		r_max,
		" (dropped: ",
		paste(dropped_times, collapse = ", "),
		"). The units that started treatment at ",
		r_max,
		" serve as the never-treated comparison group in the truncated ",
		"panel. Set `allow_no_never_treated = FALSE` in the estimator call ",
		"to disable this behavior."
	)
	truncated
}

#' Shared input validation (`estimator_type` selects `checkFetwfeInputs()` vs
#' `checkEtwfeInputs()`), auto-truncation, and `prep_for_etwfe_core()` pipeline.
#' @keywords internal
#' @noRd
.run_estimator_input_prep <- function(
	pdata,
	time_var,
	unit_var,
	treatment,
	response,
	covs = c(),
	indep_counts = NA,
	sig_eps_sq = NA,
	sig_eps_c_sq = NA,
	lambda.max = NA,
	lambda.min = NA,
	nlambda = 100L,
	q = NA,
	verbose = FALSE,
	alpha = 0.05,
	add_ridge = FALSE,
	allow_no_never_treated = TRUE,
	estimator_type,
	lambda_selection = "cv",
	cv_folds = 10L,
	cv_seed = NULL
) {
	stopifnot(
		is.character(estimator_type),
		length(estimator_type) == 1,
		estimator_type %in% c("fetwfe", "etwfe")
	)

	if (estimator_type == "etwfe") {
		stopifnot(is.na(q) && is.na(lambda.max) && is.na(lambda.min))
	}

	if (estimator_type == "fetwfe") {
		ret <- checkFetwfeInputs(
			pdata = pdata,
			time_var = time_var,
			unit_var = unit_var,
			treatment = treatment,
			response = response,
			covs = covs,
			indep_counts = indep_counts,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			lambda.max = lambda.max,
			lambda.min = lambda.min,
			nlambda = nlambda,
			q = q,
			verbose = verbose,
			alpha = alpha,
			add_ridge = add_ridge,
			lambda_selection = lambda_selection,
			cv_folds = cv_folds,
			cv_seed = cv_seed
		)
	} else {
		ret <- checkEtwfeInputs(
			pdata = pdata,
			time_var = time_var,
			unit_var = unit_var,
			treatment = treatment,
			response = response,
			covs = covs,
			indep_counts = indep_counts,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			verbose = verbose,
			alpha = alpha,
			add_ridge = add_ridge
		)
	}

	pdata <- ret$pdata
	indep_count_data_available <- ret$indep_count_data_available

	pdata <- .truncate_if_no_never_treated(
		pdata,
		time_var = time_var,
		unit_var = unit_var,
		treat_var = treatment,
		allow_no_never_treated = allow_no_never_treated
	)

	res1 <- prep_for_etwfe_core(
		pdata = pdata,
		response = response,
		time_var = time_var,
		unit_var = unit_var,
		treatment = treatment,
		covs = covs,
		verbose = verbose,
		indep_count_data_available = indep_count_data_available,
		indep_counts = indep_counts
	)

	# The input check sees rows that are dropped above.
	if (length(unique(res1$y)) == 1L) {
		stop(
			sprintf(
				"The response column '%s' is constant in the rows used for estimation (units treated in the first period and truncated time periods are dropped).",
				response
			),
			call. = FALSE
		)
	}

	list(
		pdata = res1$pdata,
		covs = res1$covs,
		X_ints = res1$X_ints,
		y = res1$y,
		y_mean = res1$y_mean,
		N = res1$N,
		T = res1$T,
		d = res1$d,
		p = res1$p,
		in_sample_counts = res1$in_sample_counts,
		num_treats = res1$num_treats,
		first_inds = res1$first_inds,
		first_year = res1$first_year,
		G = res1$G,
		indep_count_data_available = indep_count_data_available
	)
}
