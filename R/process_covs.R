# Formula-interface support for the `covs` argument.

#' @title Normalize the `covs` argument to a character vector
#'
#' @description
#' Internal helper called at the top of each estimator entry point (`fetwfe()`,
#' `etwfe()`, `betwfe()`, `twfeCovs()`). Accepts a character vector (returned
#' unchanged) or a one-sided additive formula of bare variable names (e.g.,
#' `~ x1 + x2`), rejecting interactions, transformations, and `I()` wrappers.
#'
#' @param covs Character vector of column names, one-sided formula, or `NULL`
#'   (returns `character(0)`).
#' @return Character vector of column names (length 0 for `NULL`, `c()`, `~ 1`).
#' @keywords internal
#' @noRd
.process_covs_input <- function(covs) {
	if (is.null(covs)) {
		return(character(0))
	}
	if (is.character(covs)) {
		return(covs)
	}
	if (inherits(covs, "formula")) {
		# One-sided formula (`~ x1 + x2`) has length 2 (`~` and RHS).
		if (length(covs) != 2L) {
			stop(
				"`covs` formula must be one-sided (RHS only), e.g. `~ x1 + x2`. ",
				"Got: ",
				deparse(covs),
				".",
				call. = FALSE
			)
		}
		tt <- stats::terms(covs)
		term_labels <- attr(tt, "term.labels")
		# Length-zero (`~ 1` or `~ 0`) means no covariates.
		if (length(term_labels) == 0L) {
			return(character(0))
		}
		invalid <- grepl("[^A-Za-z0-9._]", term_labels)
		if (any(invalid)) {
			stop(
				"`covs` formula only supports additive bare variable names ",
				"(e.g. `~ x1 + x2`). Got non-bare term(s): ",
				paste(term_labels[invalid], collapse = ", "),
				". For derived variables, compute them in the data frame ",
				"first and pass via the character-vector form ",
				"(`covs = c(\"x1\", \"derived_x2\")`).",
				call. = FALSE
			)
		}
		return(term_labels)
	}
	stop(
		"`covs` must be a character vector of column names or a one-sided ",
		"formula (e.g. `~ x1 + x2`). Got object of class: ",
		paste(class(covs), collapse = ", "),
		".",
		call. = FALSE
	)
}
