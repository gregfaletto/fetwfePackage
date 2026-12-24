# Silence R CMD check notes for bare column names inside ggplot2::aes().
utils::globalVariables(c(
	"cohort",
	"estimate",
	"se",
	"ci_low",
	"ci_high",
	"p_value",
	"selected",
	"event_time",
	"n_cohorts"
))

#' Plot CATT or event-study estimates from a fitted FETWFE / ETWFE / BETWFE
#'
#' @description
#' Returns a ggplot object showing either event-study coefficients
#' (default; `type = "event_study"`) or per-cohort average treatment
#' effects (`type = "catt"`) from a fitted estimator. Mirrors the
#' visualization style of `did::ggdid()` from the Callaway-Sant'Anna
#' `did` package, providing a single-call route from a fitted object to
#' a publication-ready visualization.
#'
#' For `fetwfe` / `betwfe` (the bridge-penalty estimators) in the CATT
#' view, points are shape- and color-coded by whether the bridge
#' penalty left that cohort's ATT nonzero (`selected = TRUE`) or
#' zeroed it out (`selected = FALSE`). For `etwfe` (no selection),
#' all points are uniformly styled.
#'
#' @param x A fitted object from [fetwfe()], [etwfe()], or [betwfe()].
#'   (`twfeCovs` is not currently supported -- see GitHub issue #58 for
#'   the broader treatment of `twfeCovs` class methods.)
#' @param type Character; either `"event_study"` (default; event-time
#'   pooled coefficients from [eventStudy()]) or `"catt"` (per-cohort
#'   ATTs from `result$catt_df`).
#' @param conf_int Logical; if `TRUE` (default), include confidence
#'   interval error bars. When `FALSE` on a high-dimensional (`p >= N * T`)
#'   fit, no intervals are drawn and the high-dimensional post-selection
#'   caveat caption is omitted.
#' @param alpha Numeric; overrides the fit's alpha for CI computation.
#'   `NULL` (default) uses the fit's alpha (so 95% CIs when the fit's
#'   alpha is 0.05). With the default `NULL`, both views show the fit's
#'   `ci_type` band (simultaneous by default): the `"catt"` view reads the
#'   bounds stored in `catt_df`, and the `"event_study"` view re-derives them
#'   via [eventStudy()] (which inherits the fit's `ci_type`).
#'   **Asymmetry under an explicit `alpha`:** for the `"event_study"` view, the
#'   explicit alpha is forwarded to [eventStudy()], which re-runs the joint
#'   machinery and so still produces a *simultaneous* band at that alpha (when
#'   the fit's `ci_type` is `"simultaneous"`); for the `"catt"` view, an
#'   explicit alpha recomputes `ci_low` / `ci_high` from
#'   `estimate +/- qnorm(1 - alpha/2) * se`, i.e. a *pointwise* band at that
#'   alpha (the stored simultaneous bounds are at the fit's alpha and are not
#'   re-derived at a new alpha for the catt view). To plot simultaneous catt
#'   bands at a different alpha, refit at that alpha or call
#'   [simultaneousCIs()] directly.
#' @param ... Currently unused; reserved for future arguments.
#'
#' @details
#' **High-dimensional (`p >= N * T`) caveat caption.** When `x` is a
#' high-dimensional fit (`p >= N * T`) with computed standard errors
#' (`calc_ses = TRUE`), `conf_int = TRUE`, and at least one finite interval in
#' the displayed view, `plot()` adds a two-line post-selection under-coverage
#' caveat as the ggplot caption for both `type = "event_study"` and
#' `type = "catt"`, including on `ci_type = "pointwise"` fits and on
#' `type = "catt"` calls with an explicit `alpha`. The first line adjusts
#' according to whether the displayed view shows the simultaneous fallback band
#' or pointwise post-selection intervals, and the second line states the
#' estimator-specific remedy (see [simultaneousCIs()] for the uniformly valid
#' high-dimensional bootstrap band). The caption is omitted when
#' `conf_int = FALSE`, when `p < N * T`, when standard errors were not computed
#' (`calc_ses = FALSE`), or when no finite intervals are available for the
#' displayed view (for example, an all-zero-support event-study view with `NA`
#' bounds).
#'
#' @return A `ggplot` object. Users can customize further via standard
#'   ggplot layer-addition syntax (e.g.,
#'   `plot(res) + ggplot2::theme_classic()`).
#'
#' @seealso [cohortStudy()] for the per-cohort accessor;
#'   [eventStudy()] for the event-time accessor;
#'   [plot.fetwfe_etwfe()], [plot.betwfe()] for the parallel methods.
#'
#' @examples
#' \dontrun{
#'   coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
#'   dat <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   res <- fetwfeWithSimulatedData(dat)
#'   if (requireNamespace("ggplot2", quietly = TRUE)) {
#'     plot(res)                          # default: event-study coefficients
#'     plot(res, type = "catt")           # per-cohort ATTs
#'     plot(res, conf_int = FALSE)        # point estimates only
#'     plot(res, alpha = 0.1)             # 90% CIs
#'   }
#' }
#'
#' @export
plot.fetwfe <- function(
	x,
	type = c("event_study", "catt"),
	conf_int = TRUE,
	alpha = NULL,
	...
) {
	.plot_estimator(
		x,
		type = match.arg(type),
		conf_int = conf_int,
		alpha = alpha
	)
}

#' Plot CATT or event-study estimates from a fitted ETWFE
#'
#' @description
#' Parallel to [plot.fetwfe()]. ETWFE does not perform selection, so all
#' points are uniformly styled (no `selected = TRUE / FALSE` encoding).
#'
#' @inheritParams plot.fetwfe
#' @inherit plot.fetwfe details
#' @return A `ggplot` object.
#' @seealso [plot.fetwfe()] for the full documentation; [eventStudy()];
#'   [cohortStudy()].
#' @examples
#' \dontrun{
#'   coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
#'   dat <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   res <- etwfeWithSimulatedData(dat)
#'   if (requireNamespace("ggplot2", quietly = TRUE)) {
#'     plot(res)
#'   }
#' }
#' @export
plot.fetwfe_etwfe <- function(
	x,
	type = c("event_study", "catt"),
	conf_int = TRUE,
	alpha = NULL,
	...
) {
	.plot_estimator(
		x,
		type = match.arg(type),
		conf_int = conf_int,
		alpha = alpha
	)
}

#' Plot CATT or event-study estimates from a fitted BETWFE
#'
#' @description
#' Parallel to [plot.fetwfe()]. BETWFE uses the same bridge-penalty
#' selection mechanism, so `selected` is encoded the same way (TRUE
#' = nonzero, FALSE = zeroed by the bridge penalty).
#'
#' @inheritParams plot.fetwfe
#' @inherit plot.fetwfe details
#' @return A `ggplot` object.
#' @seealso [plot.fetwfe()] for the full documentation; [eventStudy()];
#'   [cohortStudy()].
#' @examples
#' \dontrun{
#'   coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
#'   dat <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
#'   res <- betwfeWithSimulatedData(dat)
#'   if (requireNamespace("ggplot2", quietly = TRUE)) {
#'     plot(res)
#'   }
#' }
#' @export
plot.betwfe <- function(
	x,
	type = c("event_study", "catt"),
	conf_int = TRUE,
	alpha = NULL,
	...
) {
	.plot_estimator(
		x,
		type = match.arg(type),
		conf_int = conf_int,
		alpha = alpha
	)
}

#' Plot is not defined for a twfeCovs fit (documented omission)
#'
#' @description
#' `plot()` is intentionally not provided for `twfeCovs()` objects (#58):
#' `twfeCovs()` estimates one pooled effect per cohort, so there is no
#' per-(cohort, time) / event-study structure to plot. Use `summary()` or
#' [tidy.twfeCovs()] for the cohort effects. Calling this method always raises
#' an error.
#'
#' @param x An object of class `"twfeCovs"`.
#' @param ... Ignored.
#' @return (none; raises an error).
#' @export
plot.twfeCovs <- function(x, ...) {
	stop(
		"plot() is not defined for twfeCovs(): it estimates one pooled effect ",
		"per cohort, so there is no per-(cohort, time) / event-study structure ",
		"to plot. Use summary() or tidy() for the cohort effects.",
		call. = FALSE
	)
}

.plot_estimator <- function(x, type, conf_int, alpha) {
	.check_for_plot(x)
	.assert_scalar_logical(conf_int, "conf_int")
	if (!requireNamespace("ggplot2", quietly = TRUE)) {
		stop(
			"plot() for fetwfe / etwfe / betwfe results requires the ",
			"`ggplot2` package. Install it with ",
			"`install.packages(\"ggplot2\")`.",
			call. = FALSE
		)
	}
	if (type == "catt") {
		return(.plot_catt(x, conf_int = conf_int, alpha = alpha))
	}
	.plot_event_study(x, conf_int = conf_int, alpha = alpha)
}

.plot_catt <- function(x, conf_int, alpha) {
	catt <- x$catt_df
	# Explicit alpha recomputes pointwise bounds; NULL keeps fit-time catt_df
	# bounds (simultaneous by default).
	if (!is.null(alpha)) {
		.validate_alpha_arg(alpha, "plot")
		bounds <- .wald_ci_bounds(catt$estimate, catt$se, alpha)
		catt$ci_low <- bounds$ci_low
		catt$ci_high <- bounds$ci_high
	}
	# Legacy no-SE fits may carry logical NA bounds; coerce to numeric.
	for (b in c("ci_low", "ci_high")) {
		if (is.logical(catt[[b]])) {
			catt[[b]] <- as.numeric(catt[[b]])
		}
	}
	# Order discrete cohorts numerically ("10" after "2"); matches
	# .truncate_catt().
	catt$cohort <- factor(
		catt$cohort,
		levels = {
			lv <- unique(catt$cohort)
			lv[order(suppressWarnings(as.numeric(lv)), lv)]
		}
	)
	p <- ggplot2::ggplot(
		catt,
		ggplot2::aes(x = cohort, y = estimate)
	)
	if (isTRUE(conf_int)) {
		p <- p +
			ggplot2::geom_errorbar(
				ggplot2::aes(ymin = ci_low, ymax = ci_high),
				width = 0.2,
				color = "gray40"
			)
	}
	if ("selected" %in% names(catt)) {
		p <- p +
			ggplot2::geom_point(
				ggplot2::aes(shape = selected, color = selected),
				size = 3
			) +
			ggplot2::scale_shape_manual(
				values = c("FALSE" = 1, "TRUE" = 16),
				name = "Selected"
			) +
			ggplot2::scale_color_manual(
				values = c("FALSE" = "gray60", "TRUE" = "steelblue"),
				name = "Selected"
			)
	} else {
		p <- p +
			ggplot2::geom_point(size = 3, color = "steelblue")
	}
	p <- p +
		ggplot2::geom_hline(
			yintercept = 0,
			linetype = "dashed",
			color = "gray50"
		) +
		ggplot2::labs(
			x = "Cohort (first-treated period)",
			y = "Treatment effect estimate",
			title = "Cohort Average Treatment Effects"
		) +
		ggplot2::theme_minimal()
	has_intervals <- any(is.finite(catt$ci_low) & is.finite(catt$ci_high))
	caption <- if (isTRUE(conf_int) && has_intervals) {
		.highdim_plot_caption(
			x,
			band_applied = is.null(alpha) && isTRUE(x$catt_band_applied)
		)
	}
	if (!is.null(caption)) {
		p <- p + ggplot2::labs(caption = caption)
	}
	p
}

.plot_event_study <- function(x, conf_int, alpha) {
	# .event_study_quiet() muffles only the classed
	# `fetwfe_highdim_postselection_band` warning; when `conf_int = TRUE` and
	# finite intervals are available, the high-dimensional caveat is surfaced
	# in the plot caption below instead, while all other warnings and errors
	# still propagate.
	es <- .event_study_quiet(x, alpha = alpha)
	p <- ggplot2::ggplot(
		es,
		ggplot2::aes(x = event_time, y = estimate)
	)
	# One row has no line to join, and geom_line() messages if asked to draw one.
	if (nrow(es) > 1L) {
		p <- p + ggplot2::geom_line(color = "steelblue")
	}
	p <- p + ggplot2::geom_point(size = 3, color = "steelblue")
	if (isTRUE(conf_int)) {
		p <- p +
			ggplot2::geom_errorbar(
				ggplot2::aes(ymin = ci_low, ymax = ci_high),
				width = 0.2,
				color = "gray40"
			)
	}
	p <- p +
		ggplot2::geom_hline(
			yintercept = 0,
			linetype = "dashed",
			color = "gray50"
		) +
		ggplot2::labs(
			x = "Event time (periods since treatment)",
			y = "Treatment effect estimate",
			title = "Event-Study Average Treatment Effects"
		) +
		ggplot2::theme_minimal()
	has_intervals <- any(is.finite(es$ci_low) & is.finite(es$ci_high))
	caption <- if (isTRUE(conf_int) && has_intervals) {
		.highdim_plot_caption(
			x,
			band_applied = isTRUE(attr(es, "band_applied"))
		)
	}
	if (!is.null(caption)) {
		p <- p + ggplot2::labs(caption = caption)
	}
	p
}
