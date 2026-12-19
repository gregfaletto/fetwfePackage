#' @import glmnet
#' @importFrom Matrix bdiag
#' @importFrom stats qnorm pnorm predict coef model.matrix setNames lm

#' @title Validate an `alpha` significance-level argument in (0, 1).
#' @keywords internal
#' @noRd
.validate_alpha_arg <- function(alpha, fn_name) {
	if (
		!is.numeric(alpha) ||
			length(alpha) != 1L ||
			is.na(alpha) ||
			alpha <= 0 ||
			alpha >= 1
	) {
		stop(
			fn_name,
			"(): `alpha` must be a single number in (0, 1).",
			call. = FALSE
		)
	}
	invisible(alpha)
}

#' Shared remedy sentence for the `p >= NT` post-selection fallback band
#' (warning, print/summary notice, and `calc_ses = FALSE` stop). Prose copies
#' also live in `simultaneousCIs()` / `eventStudy()` `@details` and
#' `vignettes/simultaneous_cis_vignette.Rmd`; keep them in sync.
#' @keywords internal
#' @noRd
.highdim_band_remedy <- function(is_fetwfe) {
	if (isTRUE(is_fetwfe)) {
		paste0(
			"Recompute with simultaneousCIs(fit, method = \"bootstrap\") for a ",
			"valid band."
		)
	} else {
		paste0(
			"No valid high-dimensional band exists for this estimator; use a ",
			"fetwfe() fit."
		)
	}
}

#' Resolve cohort count (`G` canonical, `R` deprecated alias).
#' @keywords internal
#' @noRd
.resolve_cohort_count_arg <- function(G, R, fn_name) {
	if (!is.null(R)) {
		if (!is.null(G) && !identical(as.numeric(G), as.numeric(R))) {
			stop(sprintf(
				"Supply only one of `G` or `R` to %s(); they disagree (G = %s, R = %s).",
				fn_name,
				format(G),
				format(R)
			))
		}
		warning(
			sprintf(
				"The `R` argument to %s() is deprecated and will be removed in a future release; use `G` instead.",
				fn_name
			),
			call. = FALSE
		)
		return(R)
	}
	if (is.null(G)) {
		stop(sprintf("%s() requires the cohort count `G`.", fn_name))
	}
	G
}

#' Identify treatment cohorts, validate panel balance and absorbing treatment,
#' drop units treated in the first period, and remove `treat_var` from `df`.
#' @keywords internal
#' @noRd
idCohorts <- function(df, time_var, unit_var, treat_var) {
	stopifnot(time_var %in% colnames(df))
	stopifnot(unit_var %in% colnames(df))
	stopifnot(treat_var %in% colnames(df))

	units <- unique(df[, unit_var])
	N <- length(units)
	times <- sort(unique(df[, time_var]))
	T <- length(times)

	cohorts <- list()
	for (t in 1:T) {
		cohorts[[t]] <- character()
	}
	names(cohorts) <- times

	balance_violations <- character(0)
	absorbing_violations <- character(0)

	# Sort once by (unit, time) so balanced units form contiguous T-row blocks
	# that reshape into T x N_bal matrices for column-wise checks.
	df_sorted <- df[order(df[, unit_var], df[, time_var]), , drop = FALSE]
	units_v <- df_sorted[, unit_var]
	times_v <- df_sorted[, time_var]
	treat_v <- df_sorted[, treat_var]
	units_sorted <- sort(units) # lex order matches df_sorted's unit blocks

	counts <- as.integer(tabulate(factor(units_v, levels = units_sorted)))

	bad_count_idx <- which(counts != T)
	if (length(bad_count_idx) > 0) {
		for (j in bad_count_idx) {
			s <- units_sorted[j]
			n_distinct <- length(unique(times_v[units_v == s]))
			balance_violations <- c(
				balance_violations,
				paste0(
					"unit ",
					s,
					" has ",
					counts[j],
					" observations (",
					n_distinct,
					" distinct time periods)"
				)
			)
		}
	}

	# Units with count == T can still have duplicate times within a unit.
	balanced_mask <- (counts == T)
	balanced_units <- units_sorted[balanced_mask]
	balanced_rows <- units_v %in% balanced_units
	N_bal <- length(balanced_units)

	dup_time_in_block <- logical(N_bal) # default FALSE
	if (N_bal > 0) {
		times_mat <- matrix(times_v[balanced_rows], nrow = T, ncol = N_bal)
		dup_time_in_block <- vapply(
			seq_len(N_bal),
			function(k) !isTRUE(all.equal(sort(times_mat[, k]), times)),
			logical(1)
		)
		if (any(dup_time_in_block)) {
			for (k in which(dup_time_in_block)) {
				s <- balanced_units[k]
				n_distinct <- length(unique(times_mat[, k]))
				balance_violations <- c(
					balance_violations,
					paste0(
						"unit ",
						s,
						" has ",
						T,
						" observations (",
						n_distinct,
						" distinct time periods)"
					)
				)
			}
		}
	}

	if (N_bal > 0 && any(dup_time_in_block)) {
		passed_balance_mask_in_balanced <- !dup_time_in_block
		balanced_units <- balanced_units[passed_balance_mask_in_balanced]
		balanced_rows <- units_v %in% balanced_units
		N_bal <- length(balanced_units)
	}

	if (N_bal > 0) {
		treat_mat <- matrix(treat_v[balanced_rows], nrow = T, ncol = N_bal)
		is_treat_mat <- (treat_mat == 1)
		any_treat <- colSums(is_treat_mat) > 0

		first_treat_idx <- rep(NA_integer_, N_bal)
		if (any(any_treat)) {
			first_treat_idx[any_treat] <- max.col(
				t(is_treat_mat[, any_treat, drop = FALSE]),
				ties.method = "first"
			)
		}

		abs_bad_mask <- logical(N_bal)
		treated_cols <- which(any_treat)
		for (k in treated_cols) {
			tail_vals <- treat_mat[first_treat_idx[k]:T, k]
			if (any(tail_vals != 1L)) {
				abs_bad_mask[k] <- TRUE
				absorbing_violations <- c(
					absorbing_violations,
					as.character(balanced_units[k])
				)
			}
		}

		# Preserve original `units` declaration order within each cohort.
		cohort_assign_mask <- any_treat & !abs_bad_mask
		if (any(cohort_assign_mask)) {
			to_assign_units <- balanced_units[cohort_assign_mask]
			to_assign_keys <- as.character(
				times[first_treat_idx[cohort_assign_mask]]
			)
			decl_order <- match(to_assign_units, units)
			ord <- order(decl_order)
			to_assign_units <- to_assign_units[ord]
			to_assign_keys <- to_assign_keys[ord]
			split_groups <- split(
				to_assign_units,
				factor(to_assign_keys, levels = names(cohorts))
			)
			for (key in names(split_groups)) {
				if (length(split_groups[[key]]) > 0) {
					cohorts[[key]] <- c(
						cohorts[[key]],
						as.character(split_groups[[key]])
					)
				}
			}
		}
	}

	if (
		length(balance_violations) > 0 ||
			length(absorbing_violations) > 0
	) {
		msgs <- character(0)
		if (length(balance_violations) > 0) {
			msgs <- c(
				msgs,
				paste0(
					"Panel does not appear to be balanced (expected T = ",
					T,
					" observations per unit). Violations:\n  ",
					paste(
						.truncate_violations(sort(balance_violations)),
						collapse = "\n  "
					)
				)
			)
		}
		if (length(absorbing_violations) > 0) {
			msgs <- c(
				msgs,
				paste0(
					"Treatment does not appear to be an absorbing state. ",
					"Violations (units whose treatment was 1 and later 0):\n  ",
					paste(
						.truncate_violations(sort(absorbing_violations)),
						collapse = "\n  "
					)
				)
			)
		}
		stop(paste(msgs, collapse = "\n"))
	}

	stopifnot(length(unlist(cohorts)) <= N)
	cohorts <- cohorts[lengths(cohorts) > 0]

	# Drop units treated in the first period (no pre-treatment period).
	first_time_val_char <- as.character(times[1])
	if (first_time_val_char %in% names(cohorts)) {
		first_year_cohort_units <- cohorts[[first_time_val_char]]
		if (length(first_year_cohort_units) > 0) {
			df <- df[!(df[, unit_var] %in% first_year_cohort_units), ]
			units <- unique(df[, unit_var]) # Update units
			warning(paste(
				length(first_year_cohort_units),
				"units were removed because they were treated in the first time period:",
				paste(first_year_cohort_units, collapse = ", ")
			))
		}
		cohorts[[first_time_val_char]] <- NULL # Remove this cohort entry
	}

	if (length(units) == 0) {
		stop(
			"All units were treated in the first time period or no units remain after filtering; estimating treatment effects is not possible"
		)
	}

	N <- length(units) # Update N to reflect remaining units

	df <- df[, colnames(df) != treat_var]

	# Make sure there is an empty cohort for the first time
	cohorts[[as.character(times[1])]] <- character()

	if (length(cohorts) > 0) {
		cohorts <- cohorts[order(as.numeric(names(cohorts)))]
	}

	stopifnot(length(cohorts[[1]]) == 0)

	cohorts <- cohorts[-1]

	stopifnot(all(lengths(cohorts) >= 1))
	stopifnot(length(cohorts) <= T)
	stopifnot(length(unlist(cohorts)) <= N)

	return(list(df = df, cohorts = cohorts, units = units, times = times))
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


#' Center and scale matrix columns like `base::scale()`, setting scale to 1 for
#' zero-variance columns to avoid division by zero. Attaches `"scaled:center"`
#' and `"scaled:scale"` attributes.
#' @keywords internal
#' @noRd
my_scale <- function(x) {
	n <- nrow(x)
	ctr <- colMeans(x)
	scaled <- x - rep(ctr, each = n)
	sds <- sqrt(colSums(scaled * scaled) / (n - 1))
	zero_sd <- (sds == 0)
	sds2 <- sds
	sds2[zero_sd] <- 1
	scaled <- scaled / rep(sds2, each = n)
	# Match base::scale()'s attribute contract for downstream back-transformation.
	attr(scaled, "scaled:center") <- ctr
	attr(scaled, "scaled:scale") <- sds2
	scaled
}

#' Total base treatment-effect parameters `T * G - G * (G + 1) / 2` under
#' consecutive cohort adoption (periods `2` to `G + 1`). Returns integer.
#' @keywords internal
#' @noRd
getNumTreats <- function(G, T) {
	# is.numeric(T) catches unbound `T` resolving to `base::T` (TRUE).
	stopifnot(
		is.numeric(G),
		length(G) == 1L,
		is.numeric(T),
		length(T) == 1L
	)
	# Coerce to integer (`G * (G + 1)` is even, but `/ 2` yields double).
	return(as.integer(T * G - (G * (G + 1)) / 2))
}

#' Number of `X_ints` columns preceding the base treatment-effect block:
#' cohort FE (`G`) + time FE (`T - 1`) + covariates (`d`) + cohort x cov
#' (`G * d`) + time x cov (`(T - 1) * d`). Always returns **double** (`T - 1`
#' promotes), never integer. Keep `getTreatInds()`'s independent re-derivation
#' unfolded; `R/gen_data.R`'s local `base_cols` is a separate `gen_ints = FALSE`
#' quantity.
#' @keywords internal
#' @noRd
.base_cols <- function(G, T, d) {
	# is.numeric(T) catches unbound `T` resolving to `base::T` (TRUE).
	stopifnot(
		is.numeric(G),
		length(G) == 1L,
		is.numeric(T),
		length(T) == 1L,
		is.numeric(d),
		length(d) == 1L
	)
	G + T - 1 + d + G * d + (T - 1) * d
}

#' Integer column indices of base treatment effects in `X_ints`.
#' @keywords internal
#' @noRd
getTreatInds <- function(G, T, d, num_treats) {
	base_cols <- .base_cols(G, T, d)

	# Coerce to integer (`seq()` returns double here).
	treat_inds <- as.integer(seq(from = base_cols + 1, length.out = num_treats))

	stopifnot(length(treat_inds) == num_treats)
	# Independent re-derivation cross-checking .base_cols(); do not fold.
	if (d > 0) {
		stopifnot(
			max(treat_inds) == G + T - 1 + d + G * d + (T - 1) * d + num_treats
		)
	} else {
		stopifnot(max(treat_inds) == G + T - 1 + num_treats)
	}

	stopifnot(length(treat_inds) == num_treats)

	return(treat_inds)
}

#' Total columns `p` in the full design matrix `X_ints` (pre-treatment columns
#' plus `num_treats * (1 + d)` base and treatment-covariate interaction terms).
#' @keywords internal
#' @noRd
getP <- function(G, T, d, num_treats) {
	return(.base_cols(G, T, d) + num_treats * (1 + d))
}

#' 1-based starting indices of each cohort's treatment-effect block under
#' consecutive adoption: `1 + (g - 1) * (2 * T - g) / 2`. Returns integer.
#' @keywords internal
#' @noRd
getFirstInds <- function(G, T) {
	n_treats <- getNumTreats(G = G, T = T)

	f_inds <- integer(G)
	if (G == 0) {
		return(f_inds)
	} # No cohorts, no first_inds

	for (g in 1:G) {
		# Coerce to integer so `/ 2` does not promote `f_inds` to double.
		f_inds[g] <- as.integer(1 + (g - 1) * (2 * T - g) / 2)
	}
	stopifnot(all(f_inds <= n_treats))
	stopifnot(f_inds[1] == 1)
	stopifnot(f_inds[G] == n_treats - T + G + 1)

	return(f_inds)
}

#' 1-based starting indices of each cohort's treatment-effect block for
#' arbitrary strictly increasing `cohort_offsets_int` in `2:T`:
#' `first_inds[g] = 1 + sum_{k = 1}^{g - 1} (T - offsets[k] + 1)`.
#' Reduces to `getFirstInds(G, T)` when `offsets = 2:(G + 1)`.
#' @keywords internal
#' @noRd
getFirstIndsFromOffsets <- function(cohort_offsets_int, T) {
	G <- length(cohort_offsets_int)
	if (G == 0L) {
		return(integer(0))
	}
	stopifnot(is.numeric(cohort_offsets_int) || is.integer(cohort_offsets_int))
	stopifnot(all(!is.na(cohort_offsets_int)))
	stopifnot(all(cohort_offsets_int >= 2L))
	stopifnot(all(cohort_offsets_int <= T))
	if (G > 1L) {
		stopifnot(all(diff(cohort_offsets_int) > 0L))
	}

	n_per_cohort <- as.integer(T - cohort_offsets_int + 1L)
	stopifnot(all(n_per_cohort >= 1L))

	f_inds <- integer(G)
	f_inds[1] <- 1L
	if (G > 1L) {
		f_inds[2:G] <- 1L + cumsum(n_per_cohort[seq_len(G - 1L)])
	}

	num_treats <- sum(n_per_cohort)
	stopifnot(f_inds[G] <= num_treats)
	stopifnot(f_inds[G] == num_treats - n_per_cohort[G] + 1L)

	f_inds
}

#' Rebuild sorted distinct integer time values from `x$internal$first_year` and
#' the time-dummy block's `t_<value>` names in `x$internal$X_ints` (`addDummies()`).
#' Returns `NULL` if missing, non-integer, or not strictly increasing.
#' @keywords internal
#' @noRd
.fit_time_values <- function(x) {
	first_year <- x$internal$first_year
	G <- x$G
	T <- x$T
	if (
		length(first_year) != 1L ||
			length(G) != 1L ||
			length(T) != 1L ||
			is.na(G) ||
			is.na(T)
	) {
		return(NULL)
	}
	G <- as.integer(G)
	T <- as.integer(T)
	design_names <- colnames(x$internal$X_ints)
	if (length(design_names) < G + T - 1L) {
		return(NULL)
	}
	block_names <- design_names[G + seq_len(T - 1L)]
	if (anyNA(block_names) || !all(startsWith(block_names, "t_"))) {
		return(NULL)
	}
	values <- suppressWarnings(c(
		as.integer(first_year),
		as.integer(sub("^t_", "", block_names))
	))
	if (anyNA(values) || is.unsorted(values, strictly = TRUE)) {
		return(NULL)
	}
	values
}

#' Stored cohort adoption-time labels in cohort order, or `NULL` if absent.
#' @keywords internal
#' @noRd
.fit_cohort_labels <- function(x) {
	# Primary source: names(cohort_probs); fall back to catt_df$cohort for
	# legacy saved fits whose indep cohort_probs were unnamed.
	cohort_probs <- x$cohort_probs
	cohort_names <- names(cohort_probs)
	if (
		is.null(cohort_probs) ||
			length(cohort_probs) == 0L ||
			is.null(cohort_names) ||
			any(!nzchar(cohort_names))
	) {
		if (is.null(x$catt_df) || is.null(x$catt_df$cohort)) {
			return(NULL)
		}
		cohort_names <- as.character(x$catt_df$cohort)
	}
	if (
		is.null(cohort_names) ||
			length(cohort_names) == 0L ||
			any(!nzchar(cohort_names))
	) {
		return(NULL)
	}
	cohort_names
}

#' Derive integer cohort offsets in `2:T` from a fitted object by matching
#' `.fit_cohort_labels()` into `.fit_time_values()` (paper `att.cohort.time`,
#' Section `event.study.sec`), falling back to `label - first_year + 1` (the
#' position only when time values step by 1) when time values cannot be rebuilt.
#' Returns `NULL` to signal consecutive fallback.
#' @keywords internal
#' @noRd
.derive_cohort_offsets_from_fit <- function(x) {
	cohort_names <- .fit_cohort_labels(x)
	if (is.null(cohort_names)) {
		return(NULL)
	}
	offsets_year <- suppressWarnings(as.integer(cohort_names))
	if (any(is.na(offsets_year))) {
		return(NULL)
	}

	first_year <- x$internal$first_year
	if (is.null(first_year)) {
		return(NULL)
	}
	first_year_int <- suppressWarnings(as.integer(first_year))
	if (length(first_year_int) != 1L || is.na(first_year_int)) {
		return(NULL)
	}

	time_values <- .fit_time_values(x)
	offsets <- if (is.null(time_values)) {
		offsets_year - first_year_int + 1L
	} else {
		match(offsets_year, time_values)
	}
	if (anyNA(offsets)) {
		return(NULL)
	}

	if (length(x$T) != 1L || is.na(x$T)) {
		return(NULL)
	}
	if (any(offsets < 2L) || any(offsets > as.integer(x$T))) {
		return(NULL)
	}
	if (length(offsets) > 1L && any(diff(offsets) <= 0L)) {
		return(NULL)
	}

	offsets
}

#' Compute MSE (`SSE / (N * T)`) for each column of `beta_hat` (vector accepted
#' as one column) with corresponding intercepts `eta_hat`.
#' @keywords internal
#' @noRd
sse_bridge <- function(eta_hat, beta_hat, y, X_mod, N, T) {
	beta_hat <- as.matrix(beta_hat)
	stopifnot(nrow(beta_hat) == ncol(X_mod))
	stopifnot(length(eta_hat) == ncol(beta_hat))

	y_hat <- sweep(X_mod %*% beta_hat, 2, eta_hat, "+")
	stopifnot(nrow(y_hat) == N * T)

	ret <- colSums((y - y_hat)^2) / (N * T)

	stopifnot(!anyNA(ret))
	stopifnot(all(ret >= 0))

	return(ret)
}

#' Two-sided normal p-values: `2 * pnorm(-abs(estimates / ses))` where `ses > 0`
#' and not `NA`, and `NA_real_` otherwise (avoids `0 / 0 = NaN`).
#' @keywords internal
#' @noRd
.compute_p_values <- function(estimates, ses) {
	ifelse(
		!is.na(ses) & ses > 0,
		2 * pnorm(-abs(estimates / ses)),
		NA_real_
	)
}

#' Return `TRUE` if scalar `x` is non-finite or `abs(x) > .Machine$integer.max`.
#' Strict `>` accepts `.Machine$integer.max` (default-seed clip value); `abs()`
#' matches R's symmetric `+/- 2147483647` integer bounds.
#' @keywords internal
#' @noRd
.exceeds_integer_max <- function(x) {
	# `!is.finite(x)` keeps the predicate NA-safe for callers that filter less.
	!is.finite(x) || abs(x) > .Machine$integer.max
}

#' Shared error-message tail for `.exceeds_integer_max()` violations.
#' @keywords internal
#' @noRd
.format_int_max_range <- function(value) {
	sprintf(
		"must be within +/- .Machine$integer.max (%s); got %s",
		format(.Machine$integer.max, scientific = FALSE),
		# `< 1e15` avoids huge fixed-point strings (e.g., 1e300); `digits = 15`
		# prevents 2147483647.9 from rounding to 2147483648 in the message.
		if (is.finite(value) && abs(value) < 1e15) {
			format(value, scientific = FALSE, digits = 15)
		} else {
			format(value)
		}
	)
}

#' Apply `seed`: `NULL`, scalar `NA`, or `NaN` leaves the ambient RNG untouched;
#' numeric scalars within `+/- .Machine$integer.max` call `set.seed()` (which
#' truncates non-integers, unlike `.validate_boot_args()`). Larger magnitudes
#' error (rather than clipping like `getBetaCV()`) so an out-of-range seed is
#' never silently replaced; non-numeric or non-scalar inputs also error.
#' @keywords internal
#' @noRd
.apply_seed <- function(seed) {
	if (is.null(seed)) {
		return(invisible(NULL))
	}
	if (length(seed) == 1L && is.na(seed)) {
		return(invisible(NULL))
	}
	if (is.numeric(seed) && length(seed) == 1L) {
		# Must follow the NULL/NA early returns so seed = NA stays ambient.
		if (.exceeds_integer_max(seed)) {
			stop(
				"seed ",
				.format_int_max_range(seed),
				". set.seed() coerces its argument to integer, so a larger ",
				"magnitude either becomes NA or is silently truncated to a ",
				"different seed."
			)
		}
		set.seed(seed)
		return(invisible(NULL))
	}
	stop("seed must be NULL, NA, or a single numeric value")
}

#' Evaluate `expr` (lazily) after `.apply_seed(seed)`, saving and restoring
#' `.GlobalEnv$.Random.seed` (including when absent at entry).
#' @keywords internal
#' @noRd
.with_preserved_rng <- function(seed, expr) {
	old_rng <- if (
		exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
	) {
		.GlobalEnv$.Random.seed
	} else {
		NULL
	}
	on.exit(
		{
			if (is.null(old_rng)) {
				if (
					exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
				) {
					rm(".Random.seed", envir = .GlobalEnv)
				}
			} else {
				assign(".Random.seed", old_rng, envir = .GlobalEnv)
			}
		},
		add = TRUE
	)
	.apply_seed(seed)
	force(expr)
}

#' Data-driven unit permutation for CV fold assignment (independent of unit
#' IDs). Sorts units by 10-digit quantized keys (rounding neutralizes upstream
#' sum-order floating-point drift): `abs(q)`, first design row, sign-normalized
#' `q`, and signed `q` (invariant to response shift and positive scaling, and
#' to negation apart from exact mirror twins). Uses radix passes instead of
#' `do.call(order, ...)` so `test-cluster_floor.R`'s A12 check sees no
#' `do.call()`.
#' @keywords internal
#' @noRd
.cv_unit_order <- function(X, N, T, y = NULL) {
	N <- as.integer(N)
	T <- as.integer(T)
	stopifnot(
		length(N) == 1L,
		length(T) == 1L,
		N >= 1L,
		T >= 1L,
		nrow(X) >= N * T,
		is.null(y) || length(y) >= N * T
	)
	ord <- seq_len(N)
	if (!is.null(y)) {
		dev <- matrix(as.numeric(y)[seq_len(N * T)], nrow = T)
		dev <- dev - mean(dev)
		sc <- max(abs(dev))
		if (!(sc > 0)) {
			sc <- 1
		}
		q <- round(dev / sc, 10)
		aq <- abs(q)
		for (t in rev(seq_len(T))) {
			ord <- ord[order(aq[t, ord], method = "radix")]
		}
		differs <- aq[, ord[-N], drop = FALSE] != aq[, ord[-1L], drop = FALSE]
		if (all(colSums(differs) > 0)) {
			return(ord)
		}
		first_sign <- rep(1, N)
		undecided <- rep(TRUE, N)
		for (t in seq_len(T)) {
			s <- sign(q[t, ])
			hit <- undecided & s != 0
			first_sign[hit] <- s[hit]
			undecided[hit] <- FALSE
		}
		sn <- q * rep(first_sign, each = T)
		ord <- seq_len(N)
		for (t in rev(seq_len(T))) {
			ord <- ord[order(q[t, ord], method = "radix")]
		}
		for (t in rev(seq_len(T))) {
			ord <- ord[order(sn[t, ord], method = "radix")]
		}
	}
	Xf <- as.matrix(X[(seq_len(N) - 1L) * T + 1L, , drop = FALSE])
	col_max <- apply(abs(Xf), 2L, max)
	col_max[!(col_max > 0)] <- 1
	Xq <- round(Xf / rep(col_max, each = N), 10)
	for (j in rev(seq_len(ncol(Xq)))) {
		ord <- ord[order(Xq[ord, j], method = "radix")]
	}
	if (!is.null(y)) {
		for (t in rev(seq_len(T))) {
			ord <- ord[order(aq[t, ord], method = "radix")]
		}
	}
	ord
}

#' Assign CV row fold IDs (`1..K`) in the unit-major order `ord` (followed by
#' ridge pseudo-rows past `N * T`), matching `grpreg::cv.grpreg()`'s draw. Call
#' with named arguments (`n` vs `N`) inside a seeded block.
#' @keywords internal
#' @noRd
.cv_row_folds <- function(n, N, T, K, ord) {
	stopifnot(length(ord) == N, n >= N * T)
	f <- sample(1:n %% K)
	f[f == 0] <- K
	canon <- rep((ord - 1L) * T, each = T) + rep.int(seq_len(T), N)
	if (n > N * T) {
		canon <- c(canon, seq.int(N * T + 1L, n))
	}
	fold <- f
	fold[canon] <- f
	fold
}

#' Assign CV unit fold IDs (`1..K`) over unit permutation `ord` (inside a
#' seeded block).
#' @keywords internal
#' @noRd
.cv_unit_folds <- function(N, K, ord) {
	stopifnot(length(ord) == N)
	d <- sample(rep(seq_len(K), length.out = N))
	fold <- d
	fold[ord] <- d
	fold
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
		"panel. Set `allow_no_never_treated = FALSE` to disable this ",
		"behavior."
	)
	truncated
}

#' Index range `first_inds[g]:last_ind_g` for cohort `g` within the
#' length-`num_treats` treatment-effect vector.
#' @keywords internal
#' @noRd
.cohort_block_inds <- function(g, G, first_inds, num_treats) {
	first_ind_g <- first_inds[g]
	last_ind_g <- if (g < G) first_inds[g + 1] - 1 else num_treats
	first_ind_g:last_ind_g
}

#' Length-`p` overall-ATT weight vector `a_beta` in beta space
#' (`a_beta' beta = sum_g pi_g * catt_g`), using offset-resolved cohort sizes
#' `diff(c(first_inds, num_treats + 1L))` so scattered cohorts are handled
#' accurately. Shared by `debiasedATT()` and high-dim `simultaneousCIs()` so
#' `lambda_c = "cv"` selects one shared penalty (#295).
#' @keywords internal
#' @noRd
.build_att_beta_direction <- function(
	first_inds,
	num_treats,
	G,
	p,
	treat_inds,
	cohort_probs
) {
	cohort_of_treat <- rep(
		seq_len(G),
		times = diff(c(first_inds, num_treats + 1L))
	)
	a_beta <- numeric(p)
	for (g in seq_len(G)) {
		idx <- treat_inds[cohort_of_treat == g]
		a_beta[idx] <- cohort_probs[g] / length(idx)
	}
	a_beta
}

#' Single-trial multinomial covariance matrix for cohort-membership
#' probabilities `probs`.
#' @keywords internal
#' @noRd
.multinomial_cov <- function(probs) {
	S <- -outer(probs, probs)
	diag(S) <- probs * (1 - probs)
	S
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

#' Select `indep_*` vs `in_sample_*` ATT/SE/cohort-probability outputs from a
#' `*_core()` result (`q` distinguishes bridge vs OLS SE non-NA guards).
#' @keywords internal
#' @noRd
.select_att_branch <- function(
	res,
	indep_count_data_available,
	q = NA
) {
	uses_bridge <- !is.na(q)

	if (indep_count_data_available) {
		stopifnot(!is.na(res$indep_att_hat))

		if (uses_bridge) {
			if (q < 1 && res$calc_ses) {
				stopifnot(!is.na(res$indep_att_se))
			}
		} else {
			if (res$calc_ses) {
				stopifnot(!is.na(res$indep_att_se))
			}
		}

		stopifnot(all(!is.na(res$indep_cohort_probs)))
		att_hat <- res$indep_att_hat
		att_se <- res$indep_att_se
		att_var_1 <- res$indep_att_var_1
		att_var_2 <- res$indep_att_var_2
		cohort_probs <- res$indep_cohort_probs
		cohort_probs_overall <- res$indep_cohort_probs_overall
		# Preserve cohort-year labels on unnamed indep vectors (.fit_cohort_labels()).
		names(cohort_probs) <- names(res$cohort_probs)
		names(cohort_probs_overall) <- names(res$cohort_probs_overall)
	} else {
		if (uses_bridge) {
			stopifnot(!is.na(res$in_sample_att_hat))

			if (q < 1 && res$calc_ses) {
				stopifnot(!is.na(res$in_sample_att_se))
			}
		}

		att_hat <- res$in_sample_att_hat
		att_se <- res$in_sample_att_se
		att_var_1 <- res$in_sample_att_var_1
		att_var_2 <- res$in_sample_att_var_2
		cohort_probs <- res$cohort_probs
		cohort_probs_overall <- res$cohort_probs_overall
	}

	list(
		att_hat = att_hat,
		att_se = att_se,
		att_var_1 = att_var_1,
		att_var_2 = att_var_2,
		cohort_probs = cohort_probs,
		cohort_probs_overall = cohort_probs_overall
	)
}

#' Map finite-sample variance pieces (`att_var_1`, `att_var_2`) to paper-notation
#' slots (`V_1 = N * att_var_1`, `V_2 = N * att_var_2`, `tilde_v_N = hat_v_N / T`,
#' giving `att_se = sqrt(tilde_v_N / N)` in Eq. `conf.int.form`'s Wald interval;
#' `tilde_v_N_C` Eq. `v.n.r.t.att.const`, `tilde_v_N_C_pi_hat`
#' Eq. `v.n.r.t.att.rand`, `tilde_v_N_C_pi_hat_cons` Eq. `v.n.r.t.att.rand.cons`,
#' `tilde_v_N_cons` Eq. `var.est.kock.wooldridge.subgauss.cons`). Under
#' `se_type = "cluster"`, `V_1` is the Liang-Zeger cluster-sandwich term.
#' @keywords internal
#' @noRd
.build_variance_components <- function(
	att_var_1,
	att_var_2,
	N,
	T,
	se_type,
	indep_counts_used
) {
	if (is.na(att_var_1) || is.na(att_var_2)) {
		return(list(
			att_var_1 = NA_real_,
			att_var_2 = NA_real_,
			V_1 = NA_real_,
			V_2 = NA_real_,
			tilde_v_N = NA_real_,
			hat_v_N = NA_real_,
			tilde_v_N_C = NA_real_,
			tilde_v_N_C_pi_hat = NA_real_,
			tilde_v_N_C_pi_hat_cons = NA_real_,
			tilde_v_N_cons = NA_real_,
			se_type = se_type,
			indep_counts_used = indep_counts_used
		))
	}

	# Tight Gaussian (Theorem 6.4(c')) and Cauchy-Schwarz bound (Theorem 6.4(c)).
	att_var_tight <- att_var_1 + att_var_2
	att_var_cons <- att_var_1 +
		att_var_2 +
		2 * sqrt(att_var_1 * att_var_2)

	att_var_headline <- .combine_att_variance(
		att_var_1,
		att_var_2,
		indep_counts_used,
		se_type
	)

	V_1 <- N * att_var_1
	V_2 <- N * att_var_2
	tilde_v_N <- N * att_var_headline
	hat_v_N <- T * tilde_v_N

	list(
		att_var_1 = att_var_1,
		att_var_2 = att_var_2,
		V_1 = V_1,
		V_2 = V_2,
		tilde_v_N = tilde_v_N,
		hat_v_N = hat_v_N,
		tilde_v_N_C = N * att_var_1,
		tilde_v_N_C_pi_hat = N * att_var_tight,
		tilde_v_N_C_pi_hat_cons = N * att_var_cons,
		tilde_v_N_cons = N * att_var_cons,
		se_type = se_type,
		indep_counts_used = indep_counts_used
	)
}

#' 4-way `grpreg::gBridge()` dispatch over non-NA `lambda.max` / `lambda.min`.
#' @keywords internal
#' @noRd
.fit_bridge_with_lambda_path <- function(
	X_final_scaled,
	y_final,
	q,
	lambda.max,
	lambda.min,
	nlambda,
	verbose
) {
	q <- as.double(q)
	if (verbose) {
		message("Estimating bridge regression...")
		t0 <- Sys.time()
	}

	if (!is.na(lambda.max) & !is.na(lambda.min)) {
		fit <- grpreg::gBridge(
			X = X_final_scaled,
			y = y_final,
			gamma = q,
			lambda.max = lambda.max,
			lambda.min = lambda.min,
			nlambda = nlambda
		)
	} else if (!is.na(lambda.max)) {
		fit <- grpreg::gBridge(
			X = X_final_scaled,
			y = y_final,
			gamma = q,
			lambda.max = lambda.max,
			nlambda = nlambda
		)
	} else if (!is.na(lambda.min)) {
		fit <- grpreg::gBridge(
			X = X_final_scaled,
			y = y_final,
			gamma = q,
			lambda.min = lambda.min,
			nlambda = nlambda
		)
	} else {
		fit <- grpreg::gBridge(
			X = X_final_scaled,
			y = y_final,
			gamma = q,
			nlambda = nlambda
		)
	}

	if (verbose) {
		message("Done! Time for estimation:")
		message(Sys.time() - t0)
	}

	list(fit = fit)
}

#' Extract `lambda.max`, `lambda.min`, and endpoint model sizes from a `gBridge`
#' fit (column 1 = smallest lambda / largest model; last column = largest
#' lambda / smallest model).
#' @keywords internal
#' @noRd
.lambda_path_diagnostics <- function(fit) {
	list(
		lambda.max = max(fit$lambda),
		lambda.min = min(fit$lambda),
		# Exclude unpenalized intercept in row 1 so sizes count selected features.
		lambda.max_model_size = sum(fit$beta[-1, ncol(fit$beta)] != 0),
		lambda.min_model_size = sum(fit$beta[-1, 1] != 0)
	)
}

#' Positive, finite response scale for `grpreg` bridge fits: `sqrt(sig_eps_sq)`
#' if finite positive scalar; else `stats::sd(y)` if finite positive; else `1`
#' (used both for bridge standardization and `.simultaneous_cis_impl()`'s
#' degeneracy reference).
#' @keywords internal
#' @noRd
.bridge_response_scale <- function(sig_eps_sq = NA_real_, y = NULL) {
	if (
		is.numeric(sig_eps_sq) &&
			length(sig_eps_sq) == 1L &&
			is.finite(sig_eps_sq) &&
			sig_eps_sq > 0
	) {
		return(sqrt(as.numeric(sig_eps_sq)))
	}
	if (!is.null(y)) {
		s <- stats::sd(as.numeric(y))
		if (is.finite(s) && s > 0) {
			return(s)
		}
	}
	1
}

#' Shared BIC/CV bridge-selection dispatch for `fetwfe_core()` and
#' `betwfe_core()`. Divides `y_final` (GLS-transformed when `gls = TRUE`, plus
#' any ridge pseudo-rows) and `y_bic` by `s = .bridge_response_scale(sig_eps_sq)`
#' (`s = 1` when `gls = FALSE`, so `gls = FALSE` is unstandardized; #490),
#' rescales `lambda.max` (`lambda.min` is a fraction in `grpreg`), and converts
#' `theta_hat`, `fit$lambda`, and lambda diagnostics back to original units.
#' @keywords internal
#' @noRd
.dispatch_bridge_selection <- function(
	lambda_selection,
	X_final_scaled,
	y_final,
	q,
	lambda.max,
	lambda.min,
	nlambda,
	cv_folds,
	cv_seed,
	N,
	T,
	p,
	X_mod_bic,
	y_bic,
	scale_center,
	scale_scale,
	verbose,
	sig_eps_sq
) {
	# On y / resp_scale, a penalty lambda is lambda / resp_scale^(2 - q)
	# (paper \eqref{opt.prob}; #490 for gls = FALSE fits).
	resp_scale <- .bridge_response_scale(sig_eps_sq)
	lambda_unit <- resp_scale^(2 - q)
	y_final <- y_final / resp_scale
	y_bic <- y_bic / resp_scale
	if (!is.na(lambda.max)) {
		lambda.max <- lambda.max / lambda_unit
	}

	if (lambda_selection == "bic") {
		bridge_fit <- .fit_bridge_with_lambda_path(
			X_final_scaled = X_final_scaled,
			y_final = y_final,
			q = q,
			lambda.max = lambda.max,
			lambda.min = lambda.min,
			nlambda = nlambda,
			verbose = verbose
		)
		res <- getBetaBIC(
			fit = bridge_fit$fit,
			N = N,
			T = T,
			p = p,
			X_mod = X_mod_bic,
			y = y_bic,
			scale_center = scale_center,
			scale_scale = scale_scale
		)
		fit <- bridge_fit$fit
		cv_seed_used <- NA_integer_
	} else {
		# cv.grpreg builds its own lambda grid; warn if BIC grid knobs were passed.
		if (!is.na(lambda.max) || !is.na(lambda.min) || nlambda != 100) {
			warning(
				"lambda.max, lambda.min, and nlambda are ignored under ",
				"lambda_selection = 'cv' (cross-validation builds its own lambda ",
				"grid). Set lambda_selection = 'bic' to use a custom lambda grid, ",
				"or omit these arguments to silence this warning.",
				call. = FALSE
			)
		}
		if (verbose) {
			message("Estimating bridge regression with 10-fold CV...")
			t0 <- Sys.time()
		}
		res <- getBetaCV(
			X_final_scaled = X_final_scaled,
			y_final = y_final,
			N = N,
			T = T,
			p = p,
			scale_center = scale_center,
			scale_scale = scale_scale,
			gamma = q,
			cv_folds = cv_folds,
			cv_seed = cv_seed
		)
		if (verbose) {
			message("Done! Time for estimation:")
			message(Sys.time() - t0)
		}
		fit <- res$fit
		cv_seed_used <- as.integer(res$cv_seed)
	}

	fit$lambda <- fit$lambda * lambda_unit
	diag <- .lambda_path_diagnostics(fit)
	list(
		theta_hat = res$theta_hat * resp_scale,
		lambda_star_ind = res$lambda_star_ind,
		lambda_star_model_size = res$lambda_star_model_size,
		fit = fit,
		lambda.max = diag$lambda.max,
		lambda.min = diag$lambda.min,
		lambda.max_model_size = diag$lambda.max_model_size,
		lambda.min_model_size = diag$lambda.min_model_size,
		cv_seed_used = cv_seed_used
	)
}

#' Return `treat_inds` and `treat_int_inds` column indices for the design matrix.
#' @keywords internal
#' @noRd
.compute_treat_inds <- function(G, T, d, num_treats, p) {
	treat_inds <- getTreatInds(G = G, T = T, d = d, num_treats = num_treats)
	# Guards check p (unseen by getTreatInds(), which owns the formula check).
	if (d > 0) {
		stopifnot(max(treat_inds) + 1 <= p)
		treat_int_inds <- (max(treat_inds) + 1):p
		stopifnot(length(treat_int_inds) == num_treats * d)
	} else {
		stopifnot(max(treat_inds) <= p)
		treat_int_inds <- c()
	}
	list(treat_inds = treat_inds, treat_int_inds = treat_int_inds)
}

#' Check that every cohort has at least `d + 1` units for `etwfe()` (warns when
#' `add_ridge = TRUE`, stops otherwise); skipped by `twfeCovs()`.
#' @keywords internal
#' @noRd
.check_cohort_rank_for_ols <- function(in_sample_counts, G, d, add_ridge) {
	warning_flag <- FALSE
	for (g in 1:(G + 1)) {
		if (in_sample_counts[g] < d + 1) {
			if (add_ridge) {
				warning_flag <- TRUE
			} else {
				stop(
					"At least one cohort contains fewer than d + 1 units. The design matrix is rank-deficient. Calculating standard errors will not be possible, and estimating treatment effects is only possible using add_ridge = TRUE."
				)
			}
		}
	}
	if (warning_flag) {
		warning(
			"At least one cohort contains fewer than d + 1 units. The design matrix is rank-deficient. Calculating standard errors will not be possible, and estimating treatment effects is only possible using add_ridge = TRUE."
		)
	}
	invisible(NULL)
}

#' Validate and unpack a `FETWFE_simulated` object for `*WithSimulatedData()`.
#' @keywords internal
#' @noRd
.unpack_simulated_obj <- function(simulated_obj) {
	if (!inherits(simulated_obj, "FETWFE_simulated")) {
		# Report error at the calling *WithSimulatedData() wrapper, not this helper.
		stop(simpleError(
			"simulated_obj must be an object of class 'FETWFE_simulated'",
			call = sys.call(-1)
		))
	}
	list(
		pdata = simulated_obj$pdata,
		time_var = simulated_obj$time_var,
		unit_var = simulated_obj$unit_var,
		treatment = simulated_obj$treatment,
		response = simulated_obj$response,
		covs = simulated_obj$covs,
		sig_eps_sq = simulated_obj$sig_eps_sq,
		sig_eps_c_sq = simulated_obj$sig_eps_c_sq,
		indep_counts = simulated_obj$indep_counts
	)
}

#' Shared post-prep assembly for `etwfe()` and `twfeCovs()` (prep and
#' arg-normalization stay in each entry point). `field_order` preserves each
#' estimator's historical top-level field order for `identical()` consumers.
#' @keywords internal
#' @noRd
.assemble_ols_estimator <- function(
	prep,
	core_fn,
	validator_fn,
	class_name,
	field_order,
	indep_counts,
	sig_eps_sq,
	sig_eps_c_sq,
	verbose,
	alpha,
	add_ridge,
	se_type,
	ci_type,
	response,
	time_var,
	unit_var,
	treatment,
	covs_orig
) {
	# d + 1 units/cohort is required only by etwfe()'s full interaction design;
	# twfeCovs() fits the collapsed design, where singular designs are caught
	# downstream by getGramInv() (calc_ses = FALSE) and the OLS core's NA check.
	if (!identical(class_name, "twfeCovs")) {
		.check_cohort_rank_for_ols(
			in_sample_counts = prep$in_sample_counts,
			G = prep$G,
			d = prep$d,
			add_ridge = add_ridge
		)
	}

	res <- core_fn(
		X_ints = prep$X_ints,
		y = prep$y,
		in_sample_counts = prep$in_sample_counts,
		N = prep$N,
		T = prep$T,
		d = prep$d,
		p = prep$p,
		num_treats = prep$num_treats,
		first_inds = prep$first_inds,
		indep_counts = indep_counts,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		verbose = verbose,
		alpha = alpha,
		add_ridge = add_ridge,
		se_type = se_type
	)

	att_branch <- .select_att_branch(
		res,
		indep_count_data_available = prep$indep_count_data_available
	)
	att_hat <- att_branch$att_hat
	att_se <- att_branch$att_se
	cohort_probs <- att_branch$cohort_probs
	cohort_probs_overall <- att_branch$cohort_probs_overall

	att_p_value <- .compute_p_values(att_hat, att_se)

	variance_components <- .build_variance_components(
		att_var_1 = att_branch$att_var_1,
		att_var_2 = att_branch$att_var_2,
		N = res$N,
		T = res$T,
		se_type = se_type,
		indep_counts_used = prep$indep_count_data_available
	)

	out <- list(
		att_hat = att_hat,
		att_se = att_se,
		att_p_value = att_p_value,
		catt_hats = res$catt_hats,
		catt_ses = res$catt_ses,
		cohort_probs = cohort_probs,
		cohort_probs_overall = cohort_probs_overall,
		catt_df = res$catt_df,
		beta_hat = res$beta_hat,
		treat_inds = res$treat_inds,
		treat_int_inds = res$treat_int_inds,
		sig_eps_sq = res$sig_eps_sq,
		sig_eps_c_sq = res$sig_eps_c_sq,
		X_ints = res$X_ints,
		y = res$y,
		X_final = res$X_final,
		y_final = res$y_final,
		N = res$N,
		T = res$T,
		G = res$G,
		R = res$G,
		d = res$d,
		p = res$p,
		alpha = alpha,
		calc_ses = res$calc_ses,
		se_type = se_type,
		indep_counts_used = prep$indep_count_data_available,
		y_mean = prep$y_mean,
		response_col_name = response,
		time_var = time_var,
		unit_var = unit_var,
		treatment = treatment,
		covs = covs_orig,
		ci_type = ci_type,
		# FALSE until .finalize_ci_type() applies a band (stays FALSE if pointwise).
		catt_band_applied = FALSE
	)

	# Preserve twfeCovs's historical field order (`alpha` after `se_type`).
	if (field_order == "twfeCovs") {
		ord <- names(out)
		ord <- ord[ord != "alpha"]
		ord <- append(ord, "alpha", after = match("se_type", ord))
		out <- out[ord]
	}

	out$internal <- list(
		X_ints = res$X_ints,
		y = res$y,
		X_final = res$X_final,
		y_final = res$y_final,
		calc_ses = res$calc_ses,
		variance_components = variance_components,
		first_year = prep$first_year
	)

	validator_fn(out)
	class(out) <- class_name
	# Runs after classing; no-op unless ci_type == "simultaneous".
	out <- .finalize_ci_type(out, alpha = alpha)
	out
}

#' Shared final-object assembler for `betwfe()` and `fetwfe()` (sibling of
#' `.assemble_ols_estimator()`). `is_fetwfe` controls the only structural
#' differences: top-level `fusion_structure`/`fusion_matrix` vs `betwfe`'s
#' top-level design/response copies, `alpha`/`calc_ses` ordering, and
#' `theta_hat`/`d_inv_treat` in `$internal`.
#' @keywords internal
#' @noRd
.assemble_bridge_estimator <- function(
	res,
	q,
	indep_count_data_available,
	lambda_selection,
	cv_folds,
	alpha,
	se_type,
	ci_type,
	y_mean,
	response,
	time_var,
	unit_var,
	treatment,
	covs_orig,
	first_year,
	is_fetwfe,
	fusion_structure = NULL,
	fusion_matrix = NULL,
	d_inv_treat = NULL
) {
	att_branch <- .select_att_branch(
		res,
		indep_count_data_available = indep_count_data_available,
		q = q
	)
	att_hat <- att_branch$att_hat
	att_se <- att_branch$att_se
	cohort_probs <- att_branch$cohort_probs
	cohort_probs_overall <- att_branch$cohort_probs_overall

	att_p_value <- .compute_p_values(att_hat, att_se)
	att_selected <- att_hat != 0

	variance_components <- .build_variance_components(
		att_var_1 = att_branch$att_var_1,
		att_var_2 = att_branch$att_var_2,
		N = res$N,
		T = res$T,
		se_type = se_type,
		indep_counts_used = indep_count_data_available
	)

	head <- list(
		att_hat = att_hat,
		att_se = att_se,
		att_p_value = att_p_value,
		att_selected = att_selected,
		catt_hats = res$catt_hats,
		catt_ses = res$catt_ses,
		cohort_probs = cohort_probs,
		cohort_probs_overall = cohort_probs_overall,
		catt_df = res$catt_df,
		beta_hat = res$beta_hat,
		treat_inds = res$treat_inds,
		treat_int_inds = res$treat_int_inds,
		sig_eps_sq = res$sig_eps_sq,
		sig_eps_c_sq = res$sig_eps_c_sq,
		lambda.max = res$lambda.max,
		lambda.max_model_size = res$lambda.max_model_size,
		lambda.min = res$lambda.min,
		lambda.min_model_size = res$lambda.min_model_size,
		lambda_star = res$lambda_star,
		lambda_star_model_size = res$lambda_star_model_size,
		lambda_selection = lambda_selection,
		cv_folds = if (lambda_selection == "cv") {
			as.integer(cv_folds)
		} else {
			NA_integer_
		},
		cv_seed = res$cv_seed_used
	)

	# Keep fusion_matrix inside list() so its slot name survives when NULL
	# (post-hoc `out$x <- NULL` drops the name).
	block_a <- if (is_fetwfe) {
		list(fusion_structure = fusion_structure, fusion_matrix = fusion_matrix)
	} else {
		list(
			X_ints = res$X_ints,
			y = res$y,
			X_final = res$X_final,
			y_final = res$y_final
		)
	}

	dims <- list(
		N = res$N,
		T = res$T,
		G = res$G,
		R = res$G,
		d = res$d,
		p = res$p
	)

	# Preserve historical alpha/calc_ses order (pinned by
	# test-bridge-out-list-field-order-343.R).
	block_b <- if (is_fetwfe) {
		list(alpha = alpha, calc_ses = res$calc_ses)
	} else {
		list(calc_ses = res$calc_ses, alpha = alpha)
	}

	tail <- list(
		se_type = se_type,
		indep_counts_used = indep_count_data_available,
		y_mean = y_mean,
		response_col_name = response,
		time_var = time_var,
		unit_var = unit_var,
		treatment = treatment,
		covs = covs_orig,
		ci_type = ci_type,
		# FALSE until .finalize_ci_type() applies a band (stays FALSE if pointwise).
		catt_band_applied = FALSE
	)

	out <- c(head, block_a, dims, block_b, tail)

	# Keep d_inv_treat inside list() so its slot name survives when NULL.
	out$internal <- c(
		list(
			X_ints = res$X_ints,
			y = res$y,
			X_final = res$X_final,
			y_final = res$y_final
		),
		if (is_fetwfe) list(theta_hat = res$theta_hat) else list(),
		list(
			calc_ses = res$calc_ses,
			variance_components = variance_components,
			first_year = first_year
		),
		if (is_fetwfe) list(d_inv_treat = d_inv_treat) else list()
	)

	# .finalize_ci_type() needs class set; no-op unless ci_type == "simultaneous".
	if (is_fetwfe) {
		.validate_fetwfe(out)
		class(out) <- "fetwfe"
	} else {
		.validate_betwfe(out)
		class(out) <- "betwfe"
	}
	out <- .finalize_ci_type(out, alpha = alpha)
	out
}
