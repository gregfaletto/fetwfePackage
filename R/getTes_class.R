#' @title Compute True Treatment Effects Output Class
#' @description S3 class for the output of \code{getTes()}.
#' @name FETWFE_tes-class
NULL

# No-op for marginal or older serialized objects lacking assignment_type.
.cat_tes_assignment_dgp <- function(x) {
	if (is.null(x$assignment_type) || x$assignment_type == "marginal") {
		return(invisible(NULL))
	}
	cat("Cohort assignment DGP:\n")
	cat(sprintf("  %-16s: %s\n", "Type", x$assignment_type))
	if (!is.null(x$assignment_strength)) {
		cat(sprintf("  %-16s: %.4f\n", "Strength", x$assignment_strength))
	}
	cat(sprintf(
		"  %-16s: %s\n",
		"Cohort weights",
		paste(sprintf("%.4f", x$cohort_weights), collapse = ", ")
	))
	cat("\n")
	invisible(NULL)
}

# Cohort adoption times (fallback g + 1 for older objects lacking the slot).
.resolve_tes_cohort_times <- function(x) {
	if (!is.null(x$cohort_times)) {
		x$cohort_times
	} else {
		as.integer(seq_along(x$actual_cohort_tes) + 1L)
	}
}

.cat_tes_cohort_effects <- function(x) {
	cohort_times <- .resolve_tes_cohort_times(x)
	cat("Cohort effects:\n")
	for (g in seq_along(x$actual_cohort_tes)) {
		cat(sprintf(
			"  Cohort %d: %.4f\n",
			cohort_times[g],
			x$actual_cohort_tes[g]
		))
	}
	cat("\n")
	invisible(NULL)
}

# No-op for older serialized objects lacking actual_event_time_tes.
.cat_tes_event_time_effects <- function(x) {
	ev <- x$actual_event_time_tes
	if (is.null(ev)) {
		return(invisible(NULL))
	}
	cat("Event-time effects:\n")
	for (k in seq_along(ev)) {
		cat(sprintf(
			"  Event time %s: %s\n",
			names(ev)[k],
			if (is.na(ev[k])) "<NA>" else sprintf("%.4f", ev[k])
		))
	}
	cat("\n")
	invisible(NULL)
}

.cat_tes_generated_from <- function(x) {
	cat("Generated from:\n")
	cat(sprintf("  Cohorts (G)      : %d\n", x$G))
	cat(sprintf("  Time periods (T) : %d\n", x$T))
	cat(sprintf("  Covariates (d)   : %d\n", x$d))
	cat(sprintf(
		"  Seed             : %s\n",
		if (is.null(x$seed)) "<none>" else as.character(x$seed)
	))
	invisible(NULL)
}

#' @export
print.FETWFE_tes <- function(x, ...) {
	cat(
		"True Treatment Effects (from FETWFE_coefs)\n",
		"==========================================\n",
		sep = ""
	)
	cat(sprintf("Overall true ATT: %.4f\n\n", x$att_true))
	.cat_tes_cohort_effects(x)
	.cat_tes_event_time_effects(x)
	.cat_tes_assignment_dgp(x)
	.cat_tes_generated_from(x)
	invisible(x)
}

#' @export
summary.FETWFE_tes <- function(object, ...) {
	tes <- object$actual_cohort_tes
	# Guard sd() for single-cohort (G = 1) objects.
	out <- list(
		att_true = object$att_true,
		actual_cohort_tes = tes,
		actual_event_time_tes = object$actual_event_time_tes,
		G = object$G,
		R = object$G,
		T = object$T,
		d = object$d,
		seed = object$seed,
		cohort_weights = object$cohort_weights,
		cohort_times = object$cohort_times,
		assignment_type = object$assignment_type,
		assignment_strength = object$assignment_strength,
		cohort_te_stats = c(
			min = min(tes),
			max = max(tes),
			median = stats::median(tes),
			sd = if (length(tes) >= 2) stats::sd(tes) else NA_real_
		)
	)
	structure(out, class = "summary.FETWFE_tes")
}

#' @export
print.summary.FETWFE_tes <- function(x, ...) {
	cat(
		"Summary of True Treatment Effects (from FETWFE_coefs)\n",
		"=====================================================\n",
		sep = ""
	)
	cat(sprintf("Overall true ATT: %.4f\n\n", x$att_true))
	.cat_tes_cohort_effects(x)
	.cat_tes_event_time_effects(x)
	cat("Cohort effect dispersion:\n")
	cat(sprintf("  min    : %.4f\n", x$cohort_te_stats["min"]))
	cat(sprintf("  max    : %.4f\n", x$cohort_te_stats["max"]))
	cat(sprintf("  median : %.4f\n", x$cohort_te_stats["median"]))
	cat(sprintf(
		"  sd     : %s\n",
		if (is.na(x$cohort_te_stats["sd"])) {
			"<NA>"
		} else {
			sprintf("%.4f", x$cohort_te_stats["sd"])
		}
	))
	cat("\n")
	.cat_tes_assignment_dgp(x)
	.cat_tes_generated_from(x)
	invisible(x)
}
