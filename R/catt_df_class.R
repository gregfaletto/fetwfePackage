# S3 interceptors for `catt_df` that turn pre-1.11.0 Title-Case column access
# or assignment into a migration error; other access falls through via
# NextMethod(). NSE verbs (dplyr, ggplot, subset) bypass these methods.

# Single source of truth for the pre-1.11.0 -> snake_case rename; asserted on
# in tests/testthat/test-catt_df-helpful-errors.R.
.catt_df_rename_map <- c(
	"Cohort" = "cohort",
	"Estimated TE" = "estimate",
	"SE" = "se",
	"ConfIntLow" = "ci_low",
	"ConfIntHigh" = "ci_high",
	"P_value" = "p_value"
)

# Shared read/write guard. Factor selectors fall through because
# is.character() is FALSE for factors (accepted gap).
.fires_for <- function(name) {
	is.character(name) &&
		length(name) == 1L &&
		name %in% names(.catt_df_rename_map)
}

.catt_df_renamed_error <- function(name) {
	new_name <- .catt_df_rename_map[[name]]
	stop(
		sprintf(
			"Column `%s` was renamed to `%s` in fetwfe 1.11.0. See NEWS.md.",
			name,
			new_name
		),
		call. = FALSE
	)
}

#' Double-bracket access on a `catt_df` object
#'
#' Intercepts access by the pre-1.11.0 Title-Case column names
#' (`Cohort`, `Estimated TE`, `SE`, `ConfIntLow`, `ConfIntHigh`,
#' `P_value`) and stops with a migration message pointing to the new
#' snake_case name. All other access falls through to the
#' `data.frame` method via `NextMethod()`.
#'
#' @param x A `catt_df` object (data frame with class
#'   `c("catt_df", "data.frame")`).
#' @param i Index; passed through to `[[.data.frame`. Character
#'   indices matching an old column name are intercepted; other
#'   indices fall through.
#' @param ... Further arguments passed through.
#' @return The column or value, as for `[[.data.frame`.
#' @method [[ catt_df
#' @export
`[[.catt_df` <- function(x, i, ...) {
	if (.fires_for(i)) {
		.catt_df_renamed_error(i)
	}
	NextMethod()
}

#' Dollar-sign access on a `catt_df` object
#'
#' Intercepts access by the pre-1.11.0 Title-Case column names and
#' stops with a migration message. All other access falls through
#' to the `data.frame` method via `NextMethod()`.
#'
#' @param x A `catt_df` object.
#' @param name Character; the column name being accessed via `$`.
#' @return The column, as for `$.data.frame`.
#' @method $ catt_df
#' @export
`$.catt_df` <- function(x, name) {
	if (.fires_for(name)) {
		.catt_df_renamed_error(name)
	}
	NextMethod()
}

#' Single-bracket access on a `catt_df` object
#'
#' Intercepts column selection by the pre-1.11.0 Title-Case names and
#' stops with a migration message. The check fires when an old name
#' appears in the column-selector position: `j` for the `df[i, j]`
#' two-index form, or `i` for the `df[j]` one-index column-selection
#' form. Row-only access (`df[i, ]`) and access by new column names
#' fall through to the `data.frame` method via `NextMethod()`.
#'
#' @param x A `catt_df` object.
#' @param i,j Row / column selectors; see `[.data.frame`.
#' @param ... Further arguments passed through.
#' @return The selected subset, as for `[.data.frame`.
#' @method [ catt_df
#' @export
`[.catt_df` <- function(x, i, j, ...) {
	# Use nargs() to distinguish x[i] (col selection, nargs() <= 2) from
	# x[i, ] / x[i, j] (nargs() >= 3, where empty j still counts).
	col_arg <- NULL
	if (nargs() <= 2L) {
		if (!missing(i)) {
			col_arg <- i
		}
	} else {
		if (!missing(j)) {
			col_arg <- j
		}
	}
	if (
		!is.null(col_arg) &&
			is.character(col_arg) &&
			any(col_arg %in% names(.catt_df_rename_map))
	) {
		hit <- intersect(col_arg, names(.catt_df_rename_map))[1L]
		.catt_df_renamed_error(hit)
	}
	NextMethod()
}

#' Double-bracket assignment on a `catt_df` object
#'
#' Intercepts assignment by the pre-1.11.0 Title-Case column names
#' (e.g., `df[["Estimated TE"]] <- v`) and stops with a migration
#' message pointing to the new snake_case name. This closes the gap
#' where a partial migration (RHS updated to new name, LHS still old)
#' would silently append a new column rather than overwriting the
#' renamed one. All other assignment falls through to the
#' `data.frame` method via `NextMethod()`.
#'
#' @param x A `catt_df` object.
#' @param i Index; passed through to `[[<-.data.frame`. Character
#'   indices matching an old column name are intercepted.
#' @param ... Further arguments passed through.
#' @param value The value to assign.
#' @return The modified `catt_df` object, as for `[[<-.data.frame`.
#' @method [[<- catt_df
#' @export
`[[<-.catt_df` <- function(x, i, ..., value) {
	if (.fires_for(i)) {
		.catt_df_renamed_error(i)
	}
	NextMethod()
}

#' Dollar-sign assignment on a `catt_df` object
#'
#' Intercepts assignment by the pre-1.11.0 Title-Case column names
#' (e.g., `df$Cohort <- v`) and stops with a migration message. All
#' other assignment falls through to the `data.frame` method via
#' `NextMethod()`.
#'
#' @param x A `catt_df` object.
#' @param name Character; the column name being assigned via `$`.
#' @param value The value to assign.
#' @return The modified `catt_df` object, as for `$<-.data.frame`.
#' @method $<- catt_df
#' @export
`$<-.catt_df` <- function(x, name, value) {
	if (.fires_for(name)) {
		.catt_df_renamed_error(name)
	}
	NextMethod()
}

#' Single-bracket assignment on a `catt_df` object
#'
#' Intercepts column assignment by the pre-1.11.0 Title-Case names
#' and stops with a migration message. The check fires when an old
#' name appears in the column-selector position. Row-only assignment
#' (`df[i, ] <- v`) and assignment by new column names fall through
#' to the `data.frame` method via `NextMethod()`.
#'
#' The `nargs()` distinction here mirrors the read-side `[.catt_df`,
#' but the threshold shifts by one because `[<-` carries an extra
#' positional `value` argument: `df[i] <- v` has `nargs() == 3` and
#' i is the column selector; `df[i, j] <- v` and `df[i, ] <- v` have
#' `nargs() == 4` and j (if non-missing) is the column selector.
#'
#' @param x A `catt_df` object.
#' @param i,j Row / column selectors; see `[<-.data.frame`.
#' @param ... Further arguments passed through.
#' @param value The value to assign.
#' @return The modified `catt_df` object, as for `[<-.data.frame`.
#' @method [<- catt_df
#' @export
`[<-.catt_df` <- function(x, i, j, ..., value) {
	# Same nargs() split as `[.catt_df`, shifted by +1 for the `value` arg.
	col_arg <- NULL
	if (nargs() <= 3L) {
		if (!missing(i)) {
			col_arg <- i
		}
	} else {
		if (!missing(j)) {
			col_arg <- j
		}
	}
	if (
		!is.null(col_arg) &&
			is.character(col_arg) &&
			any(col_arg %in% names(.catt_df_rename_map))
	) {
		hit <- intersect(col_arg, names(.catt_df_rename_map))[1L]
		.catt_df_renamed_error(hit)
	}
	NextMethod()
}
