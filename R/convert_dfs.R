#' Convert data formatted for `att_gt()` to a dataframe suitable for `fetwfe()` / `etwfe()`
#'
#' `attgtToFetwfeDf()` reshapes and renames a panel dataset that is already
#' formatted for `did::att_gt()` (Callaway and Sant'Anna 2021) so that it can be
#' passed directly to `fetwfe()` or `etwfe()` from the `fetwfe` package. In
#' particular, it
#'   * creates an *absorbing-state* treatment dummy that equals 1 from the
#'     first treated period onward* and 0 otherwise,
#'   * (optionally) drops units that are already treated in the very first
#'     period of the sample (because `fetwfe()` removes them internally), and
#'   * returns a tidy dataframe whose column names match the arguments that
#'     `fetwfe()`/`etwfe()` expect.
#'
#' @param data A `data.frame` in **long** format containing at least the four
#'   columns used by `did::att_gt()`: outcome `yname`, time `tname`, unit id
#'   `idname`, and the first-treatment period `gname` (which is 0 for the
#'   never-treated group).
#' @param yname  Character scalar. Name of the outcome column.
#' @param tname  Character scalar. Name of the time variable (numeric or
#'   integer). This becomes `time_var` in the returned dataframe.
#' @param idname Character scalar. Name of the unit identifier. Converted to
#'   character and returned as `unit_var`.
#' @param gname  Character scalar. Name of the *group* variable holding the
#'   first period of treatment. Values must be 0 (or `Inf`, a common
#'   never-treated encoding, which is mapped to 0) for never-treated, or a
#'   positive integer representing the first treated period.
#' @param covars Character vector of additional covariate column names to carry
#'   through (default `character(0)`). These columns are left untouched and
#'   appear *after* the required columns in the returned dataframe.
#' @param drop_first_period_treated Logical. If `TRUE` (default), units that
#'   are already treated in the first sample period are removed *before*
#'   creating the treatment dummy. `fetwfe()` would do this internally, but
#'   dropping them here keeps the returned dataframe cleaner.
#' @param out_names  A named list giving the column names to use in the
#'   resulting dataframe. Defaults are `list(time = "time_var", unit =
#'   "unit_var", treatment = "treatment", response = "response")`. Override
#'   if you prefer different names (for instance, to keep the original
#'   `yname`). The vector
#'   *must* contain exactly these four names.
#' @param verbose Logical. If `TRUE`, a `message()` reports the count of
#'   first-period-treated unit-period rows dropped when
#'   `drop_first_period_treated = TRUE`. Default `FALSE` (silent).
#'
#' @return A `data.frame` with columns `time_var`, `unit_var`, `treatment`,
#'   `response`, and any covariates requested in `covars`, ready to be fed to
#'   `fetwfe()`/`etwfe()`. All required columns are of the correct type:
#'   `time_var` is integer, `unit_var` is character, `treatment` is integer
#'   0/1, and `response` is numeric.
#' @references Callaway, Brantly and Pedro H.C. Sant'Anna.
#' "Difference-in-Differences with Multiple Time Periods." Journal of
#' Econometrics, Vol. 225, No. 2, pp. 200-230, 2021.
#' \doi{10.1016/j.jeconom.2020.12.001},
#' \url{https://arxiv.org/abs/1803.09015}.
#' @examples
#' ## toy example ---------------------------------------------------------------
#' \dontrun{
#' library(did)  # provides the mpdta example dataframe
#' data(mpdta)
#'
#' head(mpdta)
#'
#' tidy_df <- attgtToFetwfeDf(
#'   data  = mpdta,
#'   yname = "lemp",
#'   tname = "year",
#'   idname = "countyreal",
#'   gname = "first.treat",
#'   covars = c("lpop"))
#'
#' head(tidy_df)
#' }
#'
#' ## Now you can call fetwfe()  ------------------------------------------------
#' # res <- fetwfe(
#' #   pdata      = tidy_df,
#' #   time_var   = "time_var",
#' #   unit_var   = "unit_var",
#' #   treatment  = "treatment",
#' #   response   = "response",
#' #   covs       = c("lpop"))
#'
#' @export
attgtToFetwfeDf <- function(
	data,
	yname,
	tname,
	idname,
	gname,
	covars = character(0),
	drop_first_period_treated = TRUE,
	out_names = list(
		time = "time_var",
		unit = "unit_var",
		treatment = "treatment",
		response = "response"
	),
	verbose = FALSE
) {
	.fetwfe_df_core(
		data = data,
		vars = list(y = yname, t = tname, id = idname, g = gname),
		covars = covars,
		drop_first_period_treated = drop_first_period_treated,
		out_names = out_names,
		verbose = verbose
	)
}

#' Convert data prepared for `etwfe::etwfe()` to the format required by
#' `fetwfe()` and `fetwfe::etwfe()`
#'
#' `etwfeToFetwfeDf()` reshapes and renames a panel dataset that is already
#' formatted for `etwfe::etwfe()` (McDermott 2024) so that it can be
#' passed directly to `fetwfe()` or `etwfe()` from the `fetwfe` package. In
#' particular, it
#'   * creates an *absorbing-state* treatment dummy that equals 1 from the
#'     first treated period onward* and 0 otherwise,
#'   * (optionally) drops units that are already treated in the very first
#'     period of the sample (because `fetwfe()` removes them internally), and
#'   * returns a tidy dataframe whose column names match the arguments that
#'     `fetwfe()`/`etwfe()` expect.
#'
#' @param data A long-format data.frame that you could already feed to `etwfe()`.
#' @param yvar Character. Column name of the outcome (left-hand side in your `fml`).
#' @param tvar Character. Column name of the time variable that you pass to `etwfe()` as `tvar`.
#' @param idvar Character. Column name of the unit identifier (the variable you would
#'   cluster on, or pass to `etwfe(..., ivar = idvar)` if you were using unit FEs).
#' @param gvar Character. Column name of the "first treated" cohort variable passed to `etwfe()` as `gvar`.
#'   Must be `0` (or `Inf`, which is mapped to `0`) for never-treated units, or the (strictly positive) first treated period.
#' @param covars Character vector of *additional* covariate columns to keep (default `character(0)`).
#' @param drop_first_period_treated Logical. Should units already treated in the very first
#'   sample period be removed?  (`fetwfe()` will drop them internally anyway, but doing it
#'   here keeps the returned dataframe clean.)  Default `TRUE`.
#' @param out_names Named list giving the column names that the returned dataframe should have.
#'   The default (`time_var`, `unit_var`, `treatment`, `response`) matches the arguments usually supplied to
#'   `fetwfe()`. **Do not change the *names* of this list** -- only the *values* -- and keep all four.
#' @param verbose Logical. If `TRUE`, a `message()` reports the count of
#'   first-period-treated unit-period rows dropped when
#'   `drop_first_period_treated = TRUE`. Default `FALSE` (silent).
#'
#' @return A tidy `data.frame` with (in this order)
#'   * `time_var`   integer,
#'   * `unit_var`   character,
#'   * `treatment`  integer 0/1 absorbing-state dummy,
#'   * `response`   numeric outcome,
#'   * any covariates requested in `covars`.
#'   Ready to pass straight to `fetwfe()` or `fetwfe::etwfe()`.
#'
#' @references McDermott G (2024). _etwfe: Extended Two-Way Fixed Effects_.
#' doi:10.32614/CRAN.package.etwfe
#' \doi{10.32614/CRAN.package.etwfe}, R package
#' version 0.5.0, \url{https://CRAN.R-project.org/package=etwfe}.
#' @examples
#' ## toy example ---------------------------------------------------------------
#' \dontrun{
#' library(did)  # provides the mpdta example dataframe
#' data(mpdta)
#'
#' head(mpdta)
#'
#' tidy_df <- etwfeToFetwfeDf(
#'   data  = mpdta,
#'   yvar = "lemp",
#'   tvar = "year",
#'   idvar = "countyreal",
#'   gvar = "first.treat",
#'   covars = c("lpop"))
#'
#' head(tidy_df)
#'
#' }
#' ## Now you can call fetwfe()  ------------------------------------------------
#' # res <- fetwfe(
#' #   pdata      = tidy_df,
#' #   time_var   = "time_var",
#' #   unit_var   = "unit_var",
#' #   treatment  = "treatment",
#' #   response   = "response",
#' #   covs       = c("lpop"))
#'
#' @export
etwfeToFetwfeDf <- function(
	data,
	yvar,
	tvar,
	idvar,
	gvar,
	covars = character(0),
	drop_first_period_treated = TRUE,
	out_names = list(
		time = "time_var",
		unit = "unit_var",
		treatment = "treatment",
		response = "response"
	),
	verbose = FALSE
) {
	.fetwfe_df_core(
		data = data,
		vars = list(y = yvar, t = tvar, id = idvar, g = gvar),
		covars = covars,
		drop_first_period_treated = drop_first_period_treated,
		out_names = out_names,
		verbose = verbose
	)
}


#' Core converter for `*ToFetwfeDf()` helpers
#' @description Shared backend for [etwfeToFetwfeDf()] and [attgtToFetwfeDf()].
#'   Validates uniqueness and unit-constant `g` (mapping `Inf -> 0`), builds
#'   `1{g > 0 & t >= g}`, optionally drops first-period treated units, and sorts
#'   by `(unit, time)`.
#' @param data Long-format `data.frame`.
#' @param vars Named list with keys `y`, `t`, `id`, `g`.
#' @param covars,drop_first_period_treated,out_names,verbose See
#'   [attgtToFetwfeDf()].
#' @return Tidy `data.frame` sorted by `(unit, time)` with row names dropped.
#' @keywords internal
#' @noRd
.fetwfe_df_core <- function(
	data,
	vars,
	covars = character(0),
	drop_first_period_treated = TRUE,
	out_names = list(
		time = "time_var",
		unit = "unit_var",
		treatment = "treatment",
		response = "response"
	),
	verbose = FALSE
) {
	stopifnot(is.data.frame(data))
	# `out_names` must be a list (not an atomic vector) because `$` indexing is
	# used below.
	out_names_required <- c("time", "unit", "treatment", "response")
	if (!is.list(out_names) || !all(out_names_required %in% names(out_names))) {
		stop(
			"`out_names` must be a list containing the four names `time`, `unit`, ",
			"`treatment`, and `response`.",
			call. = FALSE
		)
	}
	required <- unlist(vars, use.names = FALSE)
	missing <- setdiff(c(required, covars), names(data))
	if (length(missing)) {
		stop(
			"Column(s) not found in `data`: ",
			paste(missing, collapse = ", "),
			call. = FALSE
		)
	}

	outputs <- c(unlist(out_names[out_names_required]), unique(covars))
	if (anyDuplicated(outputs)) {
		stop(
			"`out_names` must be distinct and must not repeat a name in `covars`.",
			call. = FALSE
		)
	}

	df <- data[, unique(c(required, covars))]
	# as.integer() and as.numeric() return the level codes of a factor.
	for (col in c(vars$t, vars$g, vars$y)) {
		if (is.factor(df[[col]])) {
			stop(
				"`",
				col,
				"` must not be a factor; convert it with ",
				"`as.numeric(as.character())`.",
				call. = FALSE
			)
		}
	}
	# Check before as.character(), which turns a `NaN` ID into the text "NaN".
	if (anyNA(df[[vars$id]])) {
		stop("Missing values in `", vars$id, "`.", call. = FALSE)
	}
	# Check before as.integer() turns -0.5 into 0 and the first-period drop
	# removes these units.
	if (any(as.numeric(df[[vars$g]]) < 0, na.rm = TRUE)) {
		stop(
			"`",
			vars$g,
			"` has negative values; code never-treated units as 0 or `Inf`. ",
			"If cohorts start before period 1, add the same number to the time ",
			"column and to every treated unit's cohort, so that every cohort is ",
			"at least 1.",
			call. = FALSE
		)
	}
	# Kept to check that as.integer() leaves the treatment indicator unchanged.
	raw_t <- as.numeric(df[[vars$t]])
	df[[vars$t]] <- as.integer(df[[vars$t]])
	# Map `g = Inf` (never-treated in other packages) to `0` before
	# `as.integer()`, which would turn `Inf` into `NA`.
	df[[vars$g]][is.infinite(df[[vars$g]])] <- 0
	raw_g <- as.numeric(df[[vars$g]])
	df[[vars$g]] <- as.integer(df[[vars$g]])
	df[[vars$id]] <- as.character(df[[vars$id]])

	if (anyNA(df[[vars$t]])) {
		stop("Missing values in `", vars$t, "`.", call. = FALSE)
	}
	if (anyNA(df[[vars$g]])) {
		stop("Missing values in `", vars$g, "`.", call. = FALSE)
	}

	dup_rows <- duplicated(df[, c(vars$id, vars$t)])
	if (any(dup_rows)) {
		stop(
			"Each (id, time) pair must appear at most once; found duplicates.",
			call. = FALSE
		)
	}

	# as.integer() cuts a cohort of 2003.5 to 2003, which adds a treated period.
	# On some platforms it also turns the text "NaN" into 0.
	if (anyNA(raw_t) || anyNA(raw_g)) {
		stop(
			"Missing values in `",
			vars$t,
			"` or `",
			vars$g,
			"`.",
			call. = FALSE
		)
	}
	raw_treated <- raw_g > 0 & raw_t >= raw_g
	if (any(raw_treated != (df[[vars$g]] > 0 & df[[vars$t]] >= df[[vars$g]]))) {
		stop(
			"`",
			vars$g,
			"` has fractional values that change which periods count as treated ",
			"once cut to whole numbers. Give each cohort as the first treated ",
			"period, and `round()` values that miss a whole number only by ",
			"rounding error.",
			call. = FALSE
		)
	}

	g_const <- by(df, df[[vars$id]], function(x) length(unique(x[[vars$g]])))
	if (any(g_const > 1)) {
		stop(
			"`",
			vars$g,
			"` must be constant within each unit (irreversible treatment).",
			call. = FALSE
		)
	}

	first_period <- min(df[[vars$t]])
	if (drop_first_period_treated) {
		treated_first <- df[[vars$g]] != 0 & df[[vars$g]] <= first_period
		if (any(treated_first)) {
			df <- df[!treated_first, ]
			if (isTRUE(verbose)) {
				message(
					"Dropped ",
					sum(treated_first),
					" unit-period(s) treated in the first period."
				)
			}
		}
	}

	treat_dummy <- ifelse(
		df[[vars$g]] > 0 & df[[vars$t]] >= df[[vars$g]],
		1L,
		0L
	)
	# No reversal check needed: unit-constant `g` makes `1{g > 0 & t >= g}`
	# monotone within each unit by construction.

	res <- data.frame(
		df[[vars$t]],
		df[[vars$id]],
		treat_dummy,
		df[[vars$y]],
		stringsAsFactors = FALSE
	)
	names(res)[1:4] <- unlist(
		out_names[c("time", "unit", "treatment", "response")],
		use.names = FALSE
	)

	if (length(covars)) {
		res[covars] <- df[covars]
	}

	res[[out_names$time]] <- as.integer(res[[out_names$time]])
	res[[out_names$unit]] <- as.character(res[[out_names$unit]])
	res[[out_names$treatment]] <- as.integer(res[[out_names$treatment]])
	res[[out_names$response]] <- as.numeric(res[[out_names$response]])

	res <- res[order(res[[out_names$unit]], res[[out_names$time]]), ]
	rownames(res) <- NULL
	res
}
