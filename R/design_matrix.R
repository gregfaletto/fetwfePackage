# ETWFE/FETWFE design-matrix construction: factor expansion, dummy creation,
# interaction generation, and long-format regressor assembly.

#' @title Process Factor Covariates into Dummy Variables
#' @description Expands factor columns in `covs` into binary dummy columns,
#'   leaving non-factor covariates unchanged.
#' @param pdata Data frame; panel data (factor columns are replaced by dummies).
#' @param covs Character vector of covariate column names in `pdata`.
#' @return A list with `pdata` and updated `covs`.
#' @details For each factor column `v`: unused levels are dropped via
#'   `droplevels()`, and indicators are built from integer codes (`unclass(f)`)
#'   so true `NA` rows yield `NA_real_` without dropping rows while explicit
#'   `NA` levels (e.g., `exclude = NULL` / `addNA()`) encode as `0`/`1`. With
#'   two or more levels, the first present level is dropped as baseline and
#'   remaining levels become `paste(v, level, sep = "_")`; 1 level yields a
#'   single `paste(v, level, sep = "_")` column (`1` / `NA_real_`); 0 levels
#'   (all `NA`) yields a single `NA_real_` column named `v`. Stops if a
#'   generated name repeats, is a column of `pdata` that is not a factor
#'   covariate, or is already in the new `covs`.
#' @keywords internal
#' @noRd
processFactors <- function(pdata, covs) {
	new_covs <- character(0)
	n_rows <- nrow(pdata)
	# Columns that stay; a factor covariate is replaced by its own dummies.
	is_factor <- vapply(covs, function(v) is.factor(pdata[[v]]), logical(1))
	kept_cols <- setdiff(colnames(pdata), covs[is_factor])
	for (v in covs) {
		if (is.factor(pdata[[v]])) {
			f <- droplevels(pdata[[v]])
			lvls <- levels(f)
			codes <- unclass(f)
			if (length(lvls) == 0L) {
				dummies <- matrix(NA_real_, nrow = n_rows, ncol = 1L)
				dummy_names <- v
			} else if (length(lvls) == 1L) {
				dummies <- matrix(
					as.numeric(codes == 1L),
					nrow = n_rows,
					ncol = 1L
				)
				dummy_names <- paste(v, lvls[1L], sep = "_")
			} else {
				kept_idx <- seq_along(lvls)[-1L]
				kept_levels <- lvls[-1L]
				dummies <- matrix(
					vapply(
						kept_idx,
						function(k) as.numeric(codes == k),
						numeric(n_rows)
					),
					nrow = n_rows,
					ncol = length(kept_idx)
				)
				dummy_names <- paste(v, kept_levels, sep = "_")
			}
			colnames(dummies) <- dummy_names
			pdata[[v]] <- NULL
			# A repeated name would make `pdata[, covs]` pick the first match.
			taken <- unique(dummy_names[
				duplicated(dummy_names) |
					dummy_names %in% c(kept_cols, new_covs)
			])
			if (length(taken) > 0) {
				stop(
					sprintf(
						"Dummy column name(s) generated from factor covariate '%s' are not unique: %s. Rename the other column or the factor level.",
						v,
						paste(taken, collapse = ", ")
					),
					call. = FALSE
				)
			}
			pdata <- cbind(pdata, dummies)
			new_covs <- c(new_covs, dummy_names)
		} else {
			new_covs <- c(new_covs, v)
		}
	}
	return(list(pdata = pdata, covs = new_covs))
}

#' @title Prepare Design Matrix and Initial Data for FETWFE
#'
#' @description
#' Pre-processes raw panel data into the ETWFE/FETWFE design matrix `X_ints`,
#' centered response `y`, and panel metadata.
#'
#' @param data Panel `data.frame`.
#' @param time_var,unit_var,treatment,response Character column names in `data`
#'   (`time_var` integer, `unit_var` character, `treatment` absorbing 0/1
#'   integer).
#' @param covs Character vector of numeric, integer, or factor covariate column
#'   names (treated as time-invariant using period-1 values).
#' @param verbose Logical; print processing messages (default `FALSE`).
#'
#' @details
#' Pipeline order: (1) `idCohorts()` identifies cohorts/units/times and drops
#' period-1 treated units; (2) `processCovs()` applies first-period covariate
#' rules (see `processCovs()` and `@param covs` on [fetwfe()]);
#' (3) `processFactors()` expands surviving factor covariates (see
#' `processFactors()`); (4) `addDummies()` builds cohort, time (excluding
#' period 1), and treatment dummies and centers `y`; (5) `genXintsData()`
#' assembles `X_ints` with cohort-, time-, and treatment-covariate interactions.
#'
#' @return A list with `pdata`, `covs`, `X_ints`, `y`, `y_mean`, `N`, `T`, `d`,
#'   `p`, `in_sample_counts` (named, starting with `"Never_treated"`),
#'   `num_treats`, `first_inds`, and `first_year`.
#' @keywords internal
#' @noRd
prepXints <- function(
	data,
	time_var,
	unit_var,
	treatment,
	covs,
	response,
	verbose = FALSE
) {
	stopifnot(is.data.frame(data))
	stopifnot(nrow(data) >= 4)

	stopifnot(is.character(time_var))
	stopifnot(length(time_var) == 1)
	stopifnot(time_var %in% colnames(data))
	stopifnot(is.integer(data[[time_var]]))

	stopifnot(is.character(unit_var))
	stopifnot(length(unit_var) == 1)
	stopifnot(unit_var %in% colnames(data))
	stopifnot(is.character(data[[unit_var]]))

	stopifnot(is.character(treatment))
	stopifnot(length(treatment) == 1)
	stopifnot(treatment %in% colnames(data))
	stopifnot(is.integer(data[[treatment]]))
	stopifnot(all(data[, treatment] %in% c(0, 1)))

	if (length(covs) > 0) {
		stopifnot(is.character(covs))
		stopifnot(all(covs %in% colnames(data)))
		for (cov in covs) {
			stopifnot(
				is.numeric(data[[cov]]) ||
					is.integer(data[[cov]]) ||
					is.factor(data[[cov]])
			)
		}
	}

	stopifnot(is.character(response))
	stopifnot(length(response) == 1)
	stopifnot(response %in% colnames(data))
	stopifnot(is.numeric(data[[response]]) | is.integer(data[[response]]))

	stopifnot(is.logical(verbose))
	stopifnot(length(verbose) == 1)

	ret <- idCohorts(
		df = data,
		time_var = time_var,
		unit_var = unit_var,
		treat_var = treatment
	)

	data <- ret$df
	cohorts <- ret$cohorts
	units <- ret$units
	times <- ret$times

	rm(ret)

	N <- length(units)
	T <- length(times)
	G <- length(cohorts)

	stopifnot(G >= 1)
	stopifnot(T >= 2)
	stopifnot(G <= T - 1)

	N_treated <- length(unlist(cohorts))

	stopifnot(N_treated <= N)

	N_UNTREATED <- N - N_treated

	in_sample_counts <- rep(as.numeric(NA), G + 1)

	for (g in 1:G) {
		in_sample_counts[g + 1] <- length(cohorts[[g]])
	}

	in_sample_counts[1] <- N - N_treated

	stopifnot(all(in_sample_counts == round(in_sample_counts)))
	in_sample_counts <- as.integer(in_sample_counts)
	stopifnot(all(!is.na(in_sample_counts)))
	stopifnot(sum(in_sample_counts) == N)

	if (in_sample_counts[1] == 0) {
		warning(
			"No untreated units found. It will not be possible to estimate treatment effects on this data set."
		)
	}

	names(in_sample_counts) <- c("Never_treated", names(cohorts))

	ret <- processCovs(
		df = data,
		units = units,
		unit_var = unit_var,
		times = times,
		time_var = time_var,
		covs = covs,
		resp_var = response,
		T = T,
		verbose = verbose
	)

	data <- ret$df
	covs <- ret$covs

	rm(ret)

	# Expand surviving factor covariates after idCohorts() and processCovs() so
	# coding reflects period-1 values of retained units (#589; Faletto (2025),
	# Section 1 Eq. wooldridge.6.33.model / Notation and Section 2 setup.sec).
	if (length(covs) > 0) {
		pf_res <- processFactors(data, covs)
		data <- pf_res$pdata
		covs <- pf_res$covs
	}

	d <- length(covs)

	stopifnot(all(!is.na(data)))
	stopifnot(nrow(data) == N * T)

	ret <- addDummies(
		df = data,
		cohorts = cohorts,
		times = times,
		N = N,
		T = T,
		unit_var = unit_var,
		time_var = time_var,
		resp_var = response,
		n_cohorts = G
	)

	y <- ret$y
	y_mean <- ret$y_mean
	cohort_treat_names <- ret$cohort_treat_names
	first_inds <- ret$first_inds
	cohort_var_mat <- ret$cohort_var_mat
	time_var_mat <- ret$time_var_mat
	treat_var_mat <- ret$treat_var_mat

	num_treats <- ncol(treat_var_mat)

	stopifnot(num_treats == length(unlist(cohort_treat_names)))
	stopifnot(all(covs %in% colnames(data)))

	stopifnot(is.numeric(ncol(treat_var_mat)) | is.integer(ncol(treat_var_mat)))
	stopifnot(ncol(treat_var_mat) >= 1)

	covariate_mat <- as.matrix(data[, covs, drop = FALSE])

	rm(ret)

	p <- getP(G = G, T = T, d = d, num_treats = num_treats)

	stopifnot(ncol(cohort_var_mat) == G)
	stopifnot(is.matrix(covariate_mat))

	X_ints <- genXintsData(
		cohort_fe = cohort_var_mat,
		time_fe = time_var_mat,
		X_long = covariate_mat,
		treat_mat_long = treat_var_mat,
		N = N,
		G = G,
		T = T,
		d = d,
		N_UNTREATED = N_UNTREATED,
		p = p
	)

	return(list(
		pdata = data,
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
		# Expose earliest time period so downstream consumers (notably
		# `eventStudy()`) map `cohort_probs` year-string names to 1-based panel
		# offsets; without it consecutive offsets would be assumed, failing on
		# scattered adoption years (see `.derive_cohort_offsets_from_fit()` and
		# `getFirstIndsFromOffsets()` in R/utility.R).
		first_year = times[1]
	))
}

#' Process Covariates for FETWFE
#'
#' @param df Panel `data.frame` from `idCohorts()`.
#' @param units Character vector of unique unit identifiers.
#' @param unit_var,time_var,resp_var Character column names in `df`.
#' @param times Sorted unique time periods.
#' @param covs Character vector of covariate names.
#' @param T Integer; total number of unique time periods.
#' @param verbose Logical; print covariate-processing messages.
#'
#' @details
#' Applies the covariate processing rules documented under `@param covs` on
#' [fetwfe()] (first-period `NA` drop, first-period constancy drop, and
#' broadcast of first-period values across all `T` rows) and sorts `df` by
#' `(unit_var, time_var)`. Stops if a remaining covariate has an infinite
#' (`Inf` or `-Inf`) first-period value. See inline comments in the body for
#' the row-ordering invariant.
#'
#' @return A list with sorted `df` and surviving `covs`.
#' @keywords internal
#' @noRd
processCovs <- function(
	df,
	units,
	unit_var,
	times,
	time_var,
	covs,
	resp_var,
	T,
	verbose = FALSE
) {
	# Sort by (unit, time) once so first-period rows sit at (1, T+1, 2T+1, ...)
	# under the T-rows-per-unit invariant.
	df <- df[
		order(df[, unit_var], df[, time_var], decreasing = FALSE),
		,
		drop = FALSE
	]

	# Defense-in-depth integrity check (idCohorts() enforces this upstream);
	# tabulate-style counts stay O(N*T).
	unit_id_vec <- df[, unit_var]
	# `exclude = NA` because table() also drops the text "NaN" by default.
	row_counts <- table(unit_id_vec, exclude = NA)
	expected_units <- as.character(units)
	# Use match() against names(row_counts) instead of character subscripting so
	# an empty-string unit ID "" does not return NA in R.
	row_counts_named <- as.integer(row_counts)[match(
		expected_units,
		names(row_counts)
	)]
	bad_unit_idx <- which(is.na(row_counts_named) | row_counts_named != T)
	if (length(bad_unit_idx) > 0) {
		s <- expected_units[bad_unit_idx[1]]
		df_s <- df[df[, unit_var] == s, , drop = FALSE]
		stop(paste0(
			"Unit ",
			s,
			" does not have exactly T = ",
			T,
			" observations covering all time periods (got ",
			nrow(df_s),
			" observations, ",
			length(unique(df_s[, time_var])),
			" distinct time periods)."
		))
	}
	# Compare each unit's contiguous time vector to canonical sorted `times`
	# (O(T) sorted check ruling out duplicates and missing periods at once).
	times_sorted <- sort(times)
	unit_first_rows <- seq.int(1L, by = T, length.out = length(expected_units))
	for (k in seq_along(expected_units)) {
		start_k <- unit_first_rows[k]
		times_k <- df[start_k:(start_k + T - 1L), time_var]
		if (!identical(sort(times_k), times_sorted)) {
			s <- expected_units[k]
			df_s <- df[df[, unit_var] == s, , drop = FALSE]
			stop(paste0(
				"Unit ",
				s,
				" does not have exactly T = ",
				T,
				" observations covering all time periods (got ",
				nrow(df_s),
				" observations, ",
				length(unique(df_s[, time_var])),
				" distinct time periods)."
			))
		}
	}

	if (length(covs) == 0) {
		if (verbose) {
			message("No covariates provided; skipping covariate processing.")
		}
		df <- df[, c(resp_var, time_var, unit_var)]
		return(list(df = df, covs = covs))
	}
	d_orig <- length(covs)

	# Load-bearing row-order invariant: after the (unit, time) sort above,
	# `df_first` rows appear in the same unit order as `df`, so
	# `rep(df_first[, cov], each = T)` aligns row-for-row below. Do NOT re-sort
	# `df_first` to match `units`, or the broadcast misaligns and assigns each
	# unit another unit's first-period covariates.
	first_time_val <- times[1]
	df_first <- df[df[, time_var] == first_time_val, , drop = FALSE]
	stopifnot(nrow(df_first) == length(expected_units))

	first_period_mat <- df_first[, covs, drop = FALSE]
	has_na <- vapply(
		covs,
		function(cov_name) anyNA(first_period_mat[, cov_name]),
		logical(1)
	)
	if (verbose) {
		# Use `df_first`'s own sorted unit column (matching `first_period_mat`
		# row order), not `expected_units`.
		df_first_unit_vec <- df_first[, unit_var]
		for (cov_name in covs[has_na]) {
			bad_unit <- df_first_unit_vec[
				is.na(first_period_mat[, cov_name])
			][1]
			message(
				"Covariate '",
				cov_name,
				"' has NA or missing first period value for unit '",
				bad_unit,
				"'. Removing covariate."
			)
		}
	}
	covs_to_keep <- covs[!has_na]

	if (length(covs_to_keep) < d_orig && length(covs_to_keep) > 0) {
		removed_covs_na <- setdiff(covs, covs_to_keep)
		warning(paste(
			length(removed_covs_na),
			"covariate(s) were removed because they contained missing values in the first time period for at least one unit: ",
			paste(removed_covs_na, collapse = ", ")
		))
	} else if (length(covs_to_keep) == 0 && d_orig > 0) {
		warning(
			"All covariates were removed due to missing values in the first period for at least one unit."
		)
	}
	covs <- covs_to_keep
	d <- length(covs)

	if (d > 0) {
		first_period_mat <- df_first[, covs, drop = FALSE]
		is_constant <- vapply(
			covs,
			function(cov_name) {
				length(unique(first_period_mat[, cov_name])) == 1L
			},
			logical(1)
		)
		covs_to_remove_const <- covs[is_constant]
		if (verbose) {
			for (cov_name in covs_to_remove_const) {
				message(
					"Removing covariate because all units have the same first-period value: ",
					cov_name
				)
			}
		}
		covs <- covs[!is_constant]

		if (length(covs_to_remove_const) > 0 && length(covs) == 0) {
			warning(
				"All remaining covariates were removed because they were constant across units (based on first-period values). Continuing with no covariates."
			)
		} else if (length(covs_to_remove_const) > 0) {
			warning(paste(
				length(covs_to_remove_const),
				"covariate(s) were removed because all units had the same first-period value: ",
				paste(covs_to_remove_const, collapse = ", ")
			))
		}
		d <- length(covs)
	}

	has_inf <- vapply(
		covs,
		function(cov_name) any(is.infinite(df_first[, cov_name])),
		logical(1)
	)
	if (any(has_inf)) {
		stop(
			sprintf(
				"the covariate column(s) must not contain infinite (Inf or -Inf) values in the first time period: %s",
				paste(covs[has_inf], collapse = ", ")
			),
			call. = FALSE
		)
	}

	df <- df[, c(resp_var, time_var, unit_var, covs), drop = FALSE]

	# Broadcast each unit's first-period value across its T contiguous rows.
	if (d > 0) {
		if (verbose) {
			message(
				"Finalizing: Replacing time-varying covariate values with first-period values..."
			)
		}
		first_period_mat <- df_first[, covs, drop = FALSE]
		for (cov_name in covs) {
			df[, cov_name] <- rep(first_period_mat[, cov_name], each = T)
		}
	}

	# Already sorted above; preserve the explicit sort to make the
	# row-ordering invariant obvious to readers.
	df <- df[order(df[, unit_var], df[, time_var], decreasing = FALSE), ]

	return(list(df = df, covs = covs))
}

#' Generate Treatment Variables for Real Data
#'
#' @description
#' Creates an `N*T x (1 + n_treated_times)` integer dummy matrix for one cohort:
#' column 1 is the cohort indicator (`cohort_name`), followed by one indicator
#' per post-treatment period (`c_t_names`).
#' @param cohort_name Character; cohort dummy column name.
#' @param c_t_names Character vector of treatment-period dummy names.
#' @param N,T,n_treated_times Integers; panel size and treated-period count.
#' @param unit_vars,time_vars Length-`N*T` unit and time vectors from `df`.
#' @param cohort Character vector of unit IDs in this cohort.
#' @param treated_times Vector of post-treatment time values for this cohort.
#' @return Integer `N*T x (1 + n_treated_times)` matrix.
#' @keywords internal
#' @noRd
genTreatVarsRealData <- function(
	cohort_name,
	c_t_names,
	N,
	T,
	n_treated_times,
	unit_vars,
	time_vars,
	cohort,
	treated_times
) {
	treat_vars <- matrix(0L, nrow = N * T, ncol = 1 + n_treated_times)

	colnames(treat_vars) <- c(cohort_name, c_t_names)

	c_i_inds_units <- unit_vars %in% cohort

	treat_vars[c_i_inds_units, 1] <- 1L

	if (n_treated_times > 0) {
		for (j in seq_len(n_treated_times)) {
			treat_vars[
				(unit_vars %in% cohort) & (time_vars == treated_times[j]),
				j + 1L
			] <- 1L
		}
	}

	return(treat_vars)
}

#' Add Dummy Variables to Dataframe
#'
#' @description
#' Builds cohort dummies (`cohort_<adoption time>`), time dummies (`t_<value>`
#' for `times[2:T]`), and treatment-period dummies (`c<i>_t<time>`), and
#' centers the response `y`.
#'
#' @param df Panel `data.frame` from `idCohorts()` and `processCovs()`.
#' @param cohorts List named by cohort adoption times (must match `times`
#'   values), each element a character vector of unit IDs.
#' @param times Sorted unique time periods.
#' @param N,T,n_cohorts Integers; units, periods, and treated cohorts (`G`).
#' @param unit_var,time_var,resp_var Character column names in `df`.
#' @return A list with `time_var_mat`, `cohort_var_mat`, `treat_var_mat`, `y`,
#'   `y_mean`, `cohort_treat_names`, `time_var_names`, `cohort_vars`, and
#'   `first_inds`.
#' @keywords internal
#' @noRd
addDummies <- function(
	df,
	cohorts,
	times,
	N,
	T,
	unit_var,
	time_var,
	resp_var,
	n_cohorts
) {
	num_treats <- 0
	cohort_vars <- character()

	cohort_var_mat <- matrix(as.integer(NA), nrow = N * T, ncol = n_cohorts)
	colnames(cohort_var_mat) <- rep(NA_character_, n_cohorts)

	# Single-column NA placeholder replaced on the first cohort with treated periods.
	treat_var_mat <- matrix(as.integer(NA), nrow = N * T, ncol = 1)

	cohort_treat_names <- list()

	current_first_ind_val <- 1
	first_inds <- integer(n_cohorts)

	if (n_cohorts > 0 && length(cohorts) == 0) {
		stop("n_cohorts > 0 but the cohorts list is empty in addDummies.")
	}
	if (n_cohorts == 0 && length(cohorts) > 0) {
		stop("n_cohorts == 0 but the cohorts list is not empty in addDummies.")
	}

	for (i in 1:n_cohorts) {
		y1_treat_i <- as.integer(names(cohorts)[i])
		stopifnot(y1_treat_i <= max(times))
		stopifnot(y1_treat_i > times[1])

		treated_times_i <- times[times >= y1_treat_i]

		n_treated_times_for_cohort_i <- length(treated_times_i)
		stopifnot(n_treated_times_for_cohort_i <= T)

		if (n_treated_times_for_cohort_i == 0 && length(cohorts[[i]]) > 0) {
			warning(paste(
				"Cohort",
				names(cohorts)[i],
				"has no treated time periods within the observed times."
			))
		}

		first_inds[i] <- current_first_ind_val
		num_treats <- num_treats + n_treated_times_for_cohort_i
		current_first_ind_val <- current_first_ind_val +
			n_treated_times_for_cohort_i

		c_i_names <- paste0("c", i, "_t", treated_times_i)
		stopifnot(length(c_i_names) == n_treated_times_for_cohort_i)

		cohort_treat_names[[as.character(y1_treat_i)]] <- c_i_names

		current_cohort_var_name <- paste0("cohort_", y1_treat_i)
		cohort_vars <- c(cohort_vars, current_cohort_var_name)
		stopifnot(length(cohort_vars) == i)

		current_cohort_units <- cohorts[[i]]
		if (
			length(current_cohort_units) == 0 &&
				n_treated_times_for_cohort_i > 0
		) {
			stop("A defined cohort from names(cohorts) has no units.")
		}

		treat_vars_i <- genTreatVarsRealData(
			cohort_name = current_cohort_var_name,
			c_t_names = c_i_names,
			N = N,
			T = T,
			n_treated_times = n_treated_times_for_cohort_i,
			unit_vars = df[, unit_var],
			time_vars = df[, time_var],
			cohort = current_cohort_units,
			treated_times = treated_times_i
		)

		stopifnot(is.na(cohort_var_mat[, i]))
		stopifnot(ncol(treat_vars_i) == n_treated_times_for_cohort_i + 1)

		cohort_var_mat[, i] <- treat_vars_i[, 1]
		colnames(cohort_var_mat)[i] <- current_cohort_var_name

		if (n_treated_times_for_cohort_i > 0) {
			current_treat_dummies <- treat_vars_i[,
				2:(n_treated_times_for_cohort_i + 1),
				drop = FALSE
			]
			if (ncol(treat_var_mat) == 1 && all(is.na(treat_var_mat[, 1]))) {
				treat_var_mat <- current_treat_dummies
			} else {
				treat_var_mat <- cbind(treat_var_mat, current_treat_dummies)
			}
		}
	}

	stopifnot(all(first_inds %in% 1:num_treats) || n_cohorts == 0)
	stopifnot(length(first_inds) == n_cohorts)

	stopifnot(length(cohort_treat_names) == n_cohorts)

	if (n_cohorts == 0 || num_treats == 0) {
		treat_var_mat <- matrix(0L, nrow = N * T, ncol = 0)
	} else {
		stopifnot(
			is.numeric(ncol(treat_var_mat)) | is.integer(ncol(treat_var_mat))
		)
		stopifnot(ncol(treat_var_mat) == num_treats)
	}

	time_var_mat <- matrix(0L, nrow = N * T, ncol = T - 1)
	if (T > 1) {
		# `.fit_time_values()` (R/utility.R) reads these `t_<value>` names back.
		time_var_names <- paste0("t_", times[2:T])
		colnames(time_var_mat) <- time_var_names
		for (t_idx in 2:T) {
			actual_time_value <- times[t_idx]
			c_t_inds <- df[, time_var] %in% actual_time_value
			stopifnot(length(c_t_inds) == N * T)
			stopifnot(sum(c_t_inds) == N)

			time_var_mat[c_t_inds, t_idx - 1] <- 1L
		}
		stopifnot(all(colSums(time_var_mat) == N))
		stopifnot(length(time_var_names) == T - 1)
		stopifnot(ncol(time_var_mat) == T - 1)
	} else {
		time_var_names <- character(0)
	}

	stopifnot(
		length(unlist(cohort_treat_names)) == num_treats || num_treats == 0
	)
	stopifnot(ncol(cohort_var_mat) == n_cohorts)

	stopifnot(ncol(treat_var_mat) == num_treats)

	stopifnot(length(cohort_vars) == n_cohorts)

	# Center response (and retain the mean so augment() can return fitted
	# values on the original-response scale).
	y_mean <- mean(df[, resp_var])
	y <- df[, resp_var] - y_mean

	return(list(
		time_var_mat = time_var_mat,
		cohort_var_mat = cohort_var_mat,
		treat_var_mat = treat_var_mat,
		y = y,
		y_mean = y_mean,
		cohort_treat_names = cohort_treat_names,
		time_var_names = time_var_names,
		cohort_vars = cohort_vars,
		first_inds = first_inds
	))
}

#' Generate Fixed Effect Interactions with Covariates
#'
#' @description
#' Builds level-major cohort-covariate (`N*T x G*d`, `d` columns per cohort)
#' and time-covariate (`N*T x (T-1)*d`, `d` columns per time dummy) interaction
#' matrices (0-column matrices when `d == 0`).
#'
#' @param X_long,cohort_fe,time_fe `N*T`-row covariate, cohort-dummy, and
#'   time-dummy matrices.
#' @param N,T,G,d Integers; panel dimensions and covariate count.
#' @return A list with `X_long_cohort` and `X_long_time`.
#' @keywords internal
#' @noRd
generateFEInts <- function(X_long, cohort_fe, time_fe, N, T, G, d) {
	if (d == 0) {
		return(list(
			X_long_cohort = matrix(nrow = N * T, ncol = 0),
			X_long_time = matrix(nrow = N * T, ncol = 0)
		))
	}

	X_long_cohort <- matrix(as.numeric(NA), nrow = N * T, ncol = G * d)

	stopifnot(ncol(cohort_fe) == G)
	stopifnot(nrow(cohort_fe) == N * T)
	stopifnot(ncol(time_fe) == (T - 1) || T == 1)
	stopifnot(ncol(X_long) == d)
	stopifnot(is.matrix(X_long))
	stopifnot(!is.data.frame(X_long))

	for (g_idx in 1:G) {
		first_col_g <- (g_idx - 1) * d + 1
		last_col_g <- g_idx * d

		stopifnot(last_col_g - first_col_g + 1 == d)
		stopifnot(all(is.na(X_long_cohort[, first_col_g:last_col_g])))

		interaction_block_g <- cohort_fe[, g_idx] * X_long
		stopifnot(ncol(interaction_block_g) == d)

		X_long_cohort[, first_col_g:last_col_g] <- interaction_block_g
	}

	stopifnot(all(!is.na(X_long_cohort)))
	stopifnot(nrow(X_long_cohort) == N * T)
	stopifnot(ncol(X_long_cohort) == G * d)

	if (T > 1) {
		X_long_time <- matrix(as.numeric(NA), nrow = N * T, ncol = (T - 1) * d)
		for (t_idx in 1:(T - 1)) {
			first_col_t <- (t_idx - 1) * d + 1
			last_col_t <- t_idx * d

			stopifnot(last_col_t - first_col_t + 1 == d)
			stopifnot(all(is.na(X_long_time[, first_col_t:last_col_t])))

			interaction_block_t <- time_fe[, t_idx] * X_long
			stopifnot(ncol(interaction_block_t) == d)

			X_long_time[, first_col_t:last_col_t] <- interaction_block_t
		}
		stopifnot(all(!is.na(X_long_time)))
		stopifnot(nrow(X_long_time) == N * T)
		stopifnot(ncol(X_long_time) == (T - 1) * d)
	} else {
		X_long_time <- matrix(nrow = N * T, ncol = 0)
	}

	return(list(X_long_cohort = X_long_cohort, X_long_time = X_long_time))
}

#' Generate Treatment-Covariate Interactions
#'
#' @description
#' Centers `X_long` within each cohort (including never-treated rows where
#' `rowSums(cohort_fe) == 0`), zeroes columns identified by `.const_cols()` to
#' eliminate `colMeans()` round-off dust at any cohort size, and interacts each
#' treatment dummy with the centered covariates in level-major order
#' (`N*T x d*n_treats`, or 0 columns when `d == 0`). The simulator passes the
#' cohorts' population means as `centers` instead.
#'
#' @param treat_mat_long,X_long,cohort_fe `N*T`-row treatment-dummy, covariate,
#'   and cohort-dummy matrices.
#' @param n_treats,N,T,G,d,N_UNTREATED Integers; counts and panel dimensions.
#' @param centers `(G + 1) x d` matrix of centers, never-treated units first, or
#'   `NULL` for the sample means of each cohort.
#' @return `N*T x d*n_treats` numeric interaction matrix.
#' @keywords internal
#' @noRd
genTreatInts <- function(
	treat_mat_long,
	X_long,
	n_treats,
	cohort_fe,
	N,
	T,
	G,
	d,
	N_UNTREATED,
	centers = NULL
) {
	if (d == 0) {
		return(matrix(nrow = N * T, ncol = 0))
	}

	stopifnot(ncol(cohort_fe) == G)
	stopifnot(ncol(treat_mat_long) == n_treats)

	stopifnot(is.numeric(d) || is.integer(d))
	stopifnot(d >= 1)

	stopifnot(is.numeric(n_treats) || is.integer(n_treats))
	stopifnot(n_treats >= 1)

	stopifnot(is.numeric(N) || is.integer(N))
	stopifnot(N >= 2)

	stopifnot(is.numeric(T) || is.integer(T))
	stopifnot(T >= 2)
	X_long_treat <- matrix(as.numeric(NA), nrow = N * T, ncol = d * n_treats)

	unt_row_inds <- which(rowSums(cohort_fe) == 0)

	stopifnot(length(unt_row_inds) == N_UNTREATED * T)

	if (is.null(centers)) {
		X_long_centered <- matrix(as.numeric(NA), nrow = N * T, ncol = d)
		group_inds <- c(
			if (length(unt_row_inds) > 0L) list(unt_row_inds),
			lapply(seq_len(G), function(g) which(cohort_fe[, g] == 1))
		)

		for (inds in group_inds) {
			raw_mat <- X_long[inds, , drop = FALSE]
			new_mat <- scale(raw_mat, center = TRUE, scale = FALSE)

			stopifnot(all(!is.na(new_mat)))
			stopifnot(all(is.na(X_long_centered[inds, ])))

			# Eq. wooldridge.6.33.model / Eq. catt.t.r.est: zero colMeans() dust on
			# covariates constant within cohort g.
			const_cols <- .const_cols(raw_mat)
			if (any(const_cols)) {
				new_mat[, const_cols] <- 0
			}

			X_long_centered[inds, ] <- new_mat
		}
	} else {
		stopifnot(nrow(centers) == G + 1L, ncol(centers) == d)
		cohort_id <- as.integer(cohort_fe %*% seq_len(G)) + 1L
		X_long_centered <- X_long - centers[cohort_id, , drop = FALSE]
	}
	stopifnot(all(!is.na(X_long_centered)))

	for (i in 1:n_treats) {
		first_col_i <- (i - 1) * d + 1
		last_col_i <- i * d

		stopifnot(all(is.na(X_long_treat[, first_col_i:last_col_i])))

		X_long_treat[, first_col_i:last_col_i] <- treat_mat_long[, i] *
			X_long_centered
	}

	stopifnot(all(!is.na(X_long_treat)))
	stopifnot(nrow(X_long_treat) == N * T)
	stopifnot(ncol(X_long_treat) == n_treats * d)

	return(X_long_treat)
}

#' Generate Full Design Matrix with Interactions (`X_ints`)
#'
#' @description
#' Column-binds the 7 ETWFE blocks in canonical order: `cohort_fe` (`G`),
#' `time_fe` (`T - 1`), `X_long` (`d`), cohort-covariate (`G * d`),
#' time-covariate (`(T - 1) * d`), `treat_mat_long` (`num_treats`), and
#' treatment-covariate (`d * num_treats`).
#'
#' @param cohort_fe,time_fe,X_long,treat_mat_long `N*T`-row design blocks.
#' @param N,G,T,d,N_UNTREATED,p Integers; panel dimensions and expected column
#'   count `p`.
#'
#' @return The complete design matrix `X_ints` (`N*T` rows, `p` columns).
#' @keywords internal
#' @noRd
genXintsData <- function(
	cohort_fe,
	time_fe,
	X_long,
	treat_mat_long,
	N,
	G,
	T,
	d,
	N_UNTREATED,
	p
) {
	stopifnot(is.matrix(X_long))
	X_int <- cbind(cohort_fe, time_fe, X_long)
	stopifnot(ncol(X_int) == G + T - 1 + d)

	stopifnot(ncol(cohort_fe) == G)
	res <- generateFEInts(X_long, cohort_fe, time_fe, N, T, G, d)

	X_long_cohort <- res$X_long_cohort
	X_long_time <- res$X_long_time

	X_int <- cbind(X_int, X_long_cohort, X_long_time, treat_mat_long)

	rm(res)

	stopifnot(
		is.integer(ncol(treat_mat_long)) | is.numeric(ncol(treat_mat_long))
	)
	stopifnot(ncol(treat_mat_long) >= 1)

	stopifnot(ncol(cohort_fe) == G)

	X_long_treat <- genTreatInts(
		treat_mat_long = treat_mat_long,
		X_long = X_long,
		n_treats = ncol(treat_mat_long),
		cohort_fe = cohort_fe,
		N = N,
		T = T,
		G = G,
		d = d,
		N_UNTREATED = N_UNTREATED
	)

	X_int <- cbind(X_int, X_long_treat)

	if (ncol(X_int) != p) {
		stop(paste(
			"ncol(X_int) =",
			ncol(X_int),
			", p =",
			p,
			", G =",
			G,
			", T =",
			T,
			", d =",
			d
		))
	}

	stopifnot(ncol(X_int) == p)
	stopifnot(nrow(X_int) == N * T)

	return(X_int)
}
