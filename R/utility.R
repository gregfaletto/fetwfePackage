#' @importFrom Matrix bdiag
#' @importFrom stats qnorm pnorm predict coef model.matrix setNames lm

#' @title Assert that a user-facing argument is a numeric scalar within bounds
#' @param x Value to validate.
#' @param name Character scalar; argument name used in default error messages.
#' @param lo Numeric scalar; lower bound (default `-Inf`).
#' @param hi Numeric scalar; upper bound (default `Inf`).
#' @param lo_inclusive Logical scalar; whether `x == lo` is permitted (default
#'   `TRUE`).
#' @param hi_inclusive Logical scalar; whether `x == hi` is permitted (default
#'   `TRUE`).
#' @param allow_null Logical scalar; if `TRUE`, `x = NULL` returns
#'   `invisible(NULL)` (default `FALSE`).
#' @param allow_inf Logical scalar; if `TRUE`, infinite values within bounds
#'   are permitted while `NA`/`NaN` are still rejected (default `FALSE`).
#' @param fn_name Optional character scalar; calling function name prefixed as
#'   `"<fn_name>(): "` on failure.
#' @param msg Optional character scalar; custom error-message body (evaluated
#'   only on failure).
#' @return `invisible(x)` (or `invisible(NULL)` when `allow_null = TRUE` and
#'   `is.null(x)`).
#' @keywords internal
#' @noRd
.assert_scalar_numeric <- function(
	x,
	name,
	lo = -Inf,
	hi = Inf,
	lo_inclusive = TRUE,
	hi_inclusive = TRUE,
	allow_null = FALSE,
	allow_inf = FALSE,
	fn_name = NULL,
	msg = NULL
) {
	if (is.null(x)) {
		if (isTRUE(allow_null)) {
			return(invisible(NULL))
		}
		invalid <- TRUE
	} else {
		invalid <- !is.numeric(x) ||
			length(x) != 1L ||
			(if (allow_inf) is.na(x) else !is.finite(x)) ||
			(if (lo_inclusive) x < lo else x <= lo) ||
			(if (hi_inclusive) x > hi else x >= hi)
	}
	if (invalid) {
		prefix <- if (is.null(fn_name)) "" else paste0(fn_name, "(): ")
		body <- if (is.null(msg)) {
			null_prefix <- if (isTRUE(allow_null)) "NULL or " else ""
			finite_word <- if (isTRUE(allow_inf)) "" else "finite "
			has_lo <- is.finite(lo)
			has_hi <- is.finite(hi)
			range_desc <- if (has_lo && has_hi) {
				sprintf(
					" in %s%s, %s%s",
					if (lo_inclusive) "[" else "(",
					format(lo),
					format(hi),
					if (hi_inclusive) "]" else ")"
				)
			} else if (has_lo) {
				sprintf(" %s %s", if (lo_inclusive) ">=" else ">", format(lo))
			} else if (has_hi) {
				sprintf(" %s %s", if (hi_inclusive) "<=" else "<", format(hi))
			} else {
				""
			}
			sprintf(
				"`%s` must be %sa single %snumeric value%s.",
				name,
				null_prefix,
				finite_word,
				range_desc
			)
		} else {
			msg
		}
		stop(prefix, body, call. = FALSE)
	}
	invisible(x)
}

#' @title Assert that a user-facing argument is a non-NA logical scalar
#' @inheritParams .assert_scalar_numeric
#' @return `invisible(x)`.
#' @keywords internal
#' @noRd
.assert_scalar_logical <- function(
	x,
	name,
	fn_name = NULL,
	msg = NULL
) {
	if (!is.logical(x) || length(x) != 1L || is.na(x)) {
		prefix <- if (is.null(fn_name)) "" else paste0(fn_name, "(): ")
		body <- if (is.null(msg)) {
			sprintf("`%s` must be a single logical (TRUE or FALSE).", name)
		} else {
			msg
		}
		stop(prefix, body, call. = FALSE)
	}
	invisible(x)
}

#' @title Assert that a user-facing argument is an integer scalar within
#'   `.Machine$integer.max`
#' @inheritParams .assert_scalar_numeric
#' @param msg Optional character scalar; custom error-message body for shape,
#'   type, or bound failures (evaluated only on failure; does not override
#'   `.exceeds_integer_max()` range errors).
#' @return `as.integer(x)` (or `invisible(NULL)` when `allow_null = TRUE` and
#'   `is.null(x)`).
#' @keywords internal
#' @noRd
.assert_scalar_int <- function(
	x,
	name,
	lo = -Inf,
	hi = Inf,
	allow_null = FALSE,
	fn_name = NULL,
	msg = NULL
) {
	if (is.null(x) && isTRUE(allow_null)) {
		return(invisible(NULL))
	}
	if (
		!is.numeric(x) ||
			length(x) != 1L ||
			is.na(x) ||
			x < lo ||
			x > hi ||
			x != round(x)
	) {
		prefix <- if (is.null(fn_name)) "" else paste0(fn_name, "(): ")
		body <- if (is.null(msg)) {
			null_prefix <- if (isTRUE(allow_null)) "NULL or " else ""
			desc <- if (lo == 1 && is.infinite(hi) && hi > 0) {
				"a single positive integer"
			} else if (lo == 0 && is.infinite(hi) && hi > 0) {
				"a single non-negative integer"
			} else if (is.finite(lo) && is.finite(hi)) {
				sprintf("a single integer in [%s, %s]", format(lo), format(hi))
			} else if (is.finite(lo)) {
				sprintf("a single integer >= %s", format(lo))
			} else if (is.finite(hi)) {
				sprintf("a single integer <= %s", format(hi))
			} else {
				"a single integer"
			}
			sprintf("`%s` must be %s%s.", name, null_prefix, desc)
		} else {
			msg
		}
		stop(prefix, body, call. = FALSE)
	}
	# `Inf != round(Inf)` is `FALSE`, so `Inf` reaches `.exceeds_integer_max()`
	# and receives the range message alongside values above `.Machine$integer.max`.
	if (.exceeds_integer_max(x)) {
		prefix <- if (is.null(fn_name)) "" else paste0(fn_name, "(): ")
		stop(
			prefix,
			sprintf("`%s` %s.", name, .format_int_max_range(x)),
			call. = FALSE
		)
	}
	as.integer(x)
}

#' @title Validate an `alpha` significance-level argument in (0, 1).
#' @keywords internal
#' @noRd
.validate_alpha_arg <- function(alpha, fn_name) {
	.assert_scalar_numeric(
		alpha,
		"alpha",
		lo = 0,
		hi = 1,
		lo_inclusive = FALSE,
		hi_inclusive = FALSE,
		fn_name = fn_name,
		msg = "`alpha` must be a single number in (0, 1)."
	)
}

#' Shared remedy sentence for the `p >= NT` post-selection fallback band
#' (warning, print/summary notice, plot() caption, `calc_ses = FALSE` stop, and
#' analytic singular-Gram stop). Prose copies also live in `simultaneousCIs()` /
#' `eventStudy()` `@details`, `eventStudy()`'s `@param ci_type`, and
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

#' Identify constant or near-constant matrix columns from raw value ranges
#'
#' @description Returns `TRUE` for each column of `x` whose values are finite
#'   and satisfy `max(x_j) - min(x_j) <= 1e-12 * max(|min(x_j)|, |max(x_j)|)`.
#'   Comparing raw min/max avoids `colMeans()` summation drift on large cohorts.
#' @param x Numeric matrix.
#' @return Logical vector of length `ncol(x)`.
#' @keywords internal
#' @noRd
.const_cols <- function(x) {
	if (nrow(x) == 0L || ncol(x) == 0L) {
		return(rep(TRUE, ncol(x)))
	}
	rng <- apply(x, 2L, range)
	storage.mode(rng) <- "double"
	max_abs <- pmax(abs(rng[1L, ]), abs(rng[2L, ]))
	is.finite(max_abs) & ((rng[2L, ] - rng[1L, ]) <= 1e-12 * max_abs)
}

#' Center and scale matrix columns like `base::scale()`, zeroing columns
#' identified by `.const_cols()` or with `sds == 0` and setting their scale to
#' 1 to avoid amplifying `colMeans()` round-off dust or dividing by zero.
#' Attaches `"scaled:center"` and `"scaled:scale"` attributes.
#' @keywords internal
#' @noRd
my_scale <- function(x) {
	n <- nrow(x)
	ctr <- colMeans(x)
	scaled <- x - rep(ctr, each = n)
	sds <- sqrt(colSums(scaled * scaled) / (n - 1))
	zero_sd <- (sds == 0) | .const_cols(x)
	sds2 <- sds
	sds2[zero_sd] <- 1
	scaled <- scaled / rep(sds2, each = n)
	if (isTRUE(any(zero_sd))) {
		scaled[, zero_sd] <- 0
	}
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

#' Resolve cohort offsets and first-treatment-effect indices
#'
#' Package-wide cohort-offset resolver (`eventStudy()`, `cohortTimeATTs()`,
#' `simultaneousCIs()`, `debiasedATT()`). Falls back to `getFirstInds(G, T)`
#' when `.derive_cohort_offsets_from_fit(x)` returns `NULL`.
#'
#' @param x A fitted `"fetwfe"`, `"fetwfe_etwfe"`, `"betwfe"`, or `"twfeCovs"`
#'   object.
#' @param G,T Integers; treated cohorts and time periods.
#' @return List with `cohort_offsets_int`, `first_inds`, and `cohort_labels`
#'   (`NULL` on consecutive-cohort fallback).
#' @keywords internal
#' @noRd
.resolve_cohort_offsets_and_first_inds <- function(x, G, T) {
	cohort_offsets_int <- .derive_cohort_offsets_from_fit(x)
	if (is.null(cohort_offsets_int)) {
		list(
			cohort_offsets_int = seq.int(2L, G + 1L),
			first_inds = getFirstInds(G = G, T = T),
			cohort_labels = NULL
		)
	} else {
		list(
			cohort_offsets_int = cohort_offsets_int,
			first_inds = getFirstIndsFromOffsets(
				cohort_offsets_int = cohort_offsets_int,
				T = T
			),
			cohort_labels = .fit_cohort_labels(x)
		)
	}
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

#' Two-sided normal Wald confidence-interval bounds
#'
#' @param estimates Numeric vector of point estimates.
#' @param ses Numeric vector of standard errors (same length as `estimates`; may
#'   contain `NA` or `0`).
#' @param alpha Numeric scalar significance level in `(0, 1)`.
#' @return Named list with numeric vectors `ci_low` and `ci_high`
#'   (`estimates -/+ stats::qnorm(1 - alpha / 2) * ses`).
#' @keywords internal
#' @noRd
.wald_ci_bounds <- function(estimates, ses, alpha) {
	z <- stats::qnorm(1 - alpha / 2)
	list(
		ci_low = estimates - z * ses,
		ci_high = estimates + z * ses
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

#' Silently clip a package-computed default seed to `.Machine$integer.max`
#'
#' @param x Non-negative numeric scalar computed in double precision (e.g.,
#'   `as.numeric(N) * as.numeric(T)`); values below `-.Machine$integer.max` are
#'   outside the domain because only the upper bound is clipped.
#' @return Length-1 integer
#'   `as.integer(min(as.numeric(x), .Machine$integer.max))`.
#' @keywords internal
#' @noRd
.clip_seed_to_int_max <- function(x) {
	as.integer(min(as.numeric(x), .Machine$integer.max))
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
#' any optional tail rows past `N * T`), matching `grpreg::cv.grpreg()`'s draw
#' and shared with `glmnet::cv.glmnet()` via `.cv_lasso_glmnet_label_free()`.
#' Call with named arguments (`n` vs `N`) inside a seeded block.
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
#' accurately. Used by `.build_att_theta_direction()`.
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

#' Length-`p` overall-ATT weight vector `a_att = A' a_beta` in fused theta
#' space. Shared by `debiasedATT()` and high-dim `simultaneousCIs()` so
#' `lambda_c = "cv"` selects one shared penalty (#295). Reuses a caller-supplied
#' inverse fusion matrix `A` when non-`NULL`.
#' @param fit A fitted `"fetwfe"` object.
#' @param first_inds Integer vector of cohort-block start indices from
#'   `.resolve_cohort_offsets_and_first_inds()`.
#' @param p Integer; number of transformed design columns (defaults to `fit$p`).
#' @param A Optional precomputed inverse fusion matrix from
#'   `genFullInvFusionTransformMat()`; built when `NULL`.
#' @return Numeric vector of length `p`.
#' @keywords internal
#' @noRd
.build_att_theta_direction <- function(
	fit,
	first_inds,
	p = fit$p,
	A = NULL
) {
	G <- fit$G
	T <- fit$T
	treat_inds <- fit$treat_inds
	num_treats <- length(treat_inds)
	a_beta <- .build_att_beta_direction(
		first_inds = first_inds,
		num_treats = num_treats,
		G = G,
		p = p,
		treat_inds = treat_inds,
		cohort_probs = fit$cohort_probs
	)
	if (is.null(A)) {
		A <- genFullInvFusionTransformMat(
			first_inds = first_inds,
			T = T,
			G = G,
			d = fit$d,
			num_treats = num_treats,
			fusion_structure = fit$fusion_structure,
			d_inv_treat = fit$internal$d_inv_treat
		)
	}
	as.numeric(crossprod(A, a_beta))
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
