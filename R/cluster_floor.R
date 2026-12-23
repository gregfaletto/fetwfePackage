# Two-tier diagnostic floors for PSD variance quantities: cluster-sandwich
# quadratic forms, model-based covariance diagonals, and cohort-probability
# variances.
#
# Two helper families live here with a deliberate classing asymmetry:
#   * `.floor_cluster_quad()` (scalar): raises unclassed conditions because its
#     callers sit outside `.fit_band_for_family()`'s `tryCatch(error = ...)`,
#     pinned by A11 in `tests/testthat/test-cluster_floor.R`. If that ever
#     changes, class these conditions and re-raise them in
#     `.fit_band_for_family()`. Kept separate from `.floor_psd_diag_core()`
#     because of that classing asymmetry and wording ("on the covariance
#     diagonal" does not apply to a scalar quadratic form).
#   * `.floor_cluster_quad_diag()`, `.floor_variance_diag()`, and
#     `.floor_cohort_prob_var()` (vectorized): share `.floor_psd_diag_core()`,
#     whose conditions are classed (`fetwfe_negative_variance_floored` /
#     `fetwfe_negative_variance_catastrophic`) so `.fit_band_for_family()` can
#     capture and re-raise them outside its `tryCatch()` (see its `@details` in
#     `R/simultaneous_cis.R`).
#
# Each quantity kind is mathematically PSD (sandwich outer-product sums,
# multinomial `Sigma_pi_hat` forms, or estimated covariance diagonals), so small
# negatives are floating-point artifacts at machine epsilon (~1e-15) while
# larger negatives indicate a broken invariant or numerical breakdown:
#   q <  -1     : stop()    -- noise ceiling; relative cancellation sits at
#                              machine epsilon on a quantity scaling as
#                              response^2, so the absolute residual reaches
#                              order one only around `q ~ 1e15`, at which point
#                              `-1` would start rejecting legitimate input.
#   q <  -1e-10 : warning() -- outside FP noise (margin closes around `q ~ 4e5`);
#                              surfaces without breaking fit.
#   q in [-1e-10, 0] : floor silently to 0.
#
# Non-scalar, NA, or non-numeric inputs pass through unchanged.
#
# @param q numeric scalar -- quadratic form value to floor.
# @param site character scalar -- short site identifier for the message.
# @param err_threshold numeric scalar (default -1); `q < err_threshold` stops.
# @param warn_threshold numeric scalar (default -1e-10); `q < warn_threshold`
#   (but `>= err_threshold`) warns.
# @return `max(q, 0)` on numeric scalars; `q` unchanged on pass-through.
# @keywords internal
#' @noRd
.floor_cluster_quad <- function(
	q,
	site,
	err_threshold = -1,
	warn_threshold = -1e-10
) {
	if (length(q) != 1L || !is.numeric(q) || is.na(q)) {
		return(q)
	}
	if (q < err_threshold) {
		stop(
			"Cluster-sandwich quadratic form is catastrophically negative (",
			signif(q, 3),
			") at site '",
			site,
			"'; this indicates a bug or severe numerical breakdown. ",
			"Please file an issue at ",
			"https://github.com/gregfaletto/fetwfePackage/issues.",
			call. = FALSE
		)
	}
	if (q < warn_threshold) {
		warning(
			"Negative cluster-sandwich quadratic form (",
			signif(q, 3),
			") clipped to 0 at site '",
			site,
			"'; if the magnitude is non-trivial this may indicate ",
			"numerical instability or a regression.",
			call. = FALSE
		)
	}
	max(q, 0)
}


# Shared catastrophic-tier remedy clause for simultaneous-band sites.
# Trailing space is intentional: concatenated between sentences.
# @keywords internal
#' @noRd
.SIMULTANEOUS_BAND_REMEDY_MSG <- paste0(
	"To obtain a fit without the simultaneous band, refit with ",
	"ci_type = \"pointwise\". "
)


# Shared core of the vectorized floor family. Raises at most one aggregated
# classed condition per call (rather than one per entry, which would bury the
# signal for large `K`); see file header for why these are classed. `NA`
# entries pass through via `pmax()` / `which()`.
#
# @param v numeric vector -- covariance diagonal to floor (non-numeric passes
#   through unchanged).
# @param site character scalar -- short site identifier for the message.
# @param subject character scalar -- lowercase noun phrase (sentence-cased in
#   the error tier).
# @param err_threshold,warn_threshold numeric scalars (defaults -1, -1e-10).
# @param remedy character scalar or NULL (default `.SIMULTANEOUS_BAND_REMEDY_MSG`);
#   `NULL` omits the remedy clause for non-band sites where `ci_type = "pointwise"`
#   does not apply. Appended last so positional calls stay stable; adding a
#   formal here grows `test-cluster_floor.R`'s A5c formals pin in the same commit.
# @return `pmax(v, 0)` on numeric input; `v` unchanged on pass-through.
# @keywords internal
#' @noRd
.floor_psd_diag_core <- function(
	v,
	site,
	subject,
	err_threshold = -1,
	warn_threshold = -1e-10,
	remedy = .SIMULTANEOUS_BAND_REMEDY_MSG
) {
	if (!is.numeric(v)) {
		return(v)
	}
	err_idx <- which(v < err_threshold)
	warn_idx <- which(v < warn_threshold)
	if (length(err_idx) > 0L || length(warn_idx) > 0L) {
		fatal <- length(err_idx) > 0L
		idx <- if (fatal) err_idx else warn_idx
		# Cap rendered indices so large K cannot produce oversized messages.
		shown <- if (length(idx) > 10L) {
			paste0(paste(idx[seq_len(10L)], collapse = ", "), ", ...")
		} else {
			paste(idx, collapse = ", ")
		}
		where <- paste0(
			" at site '",
			site,
			"': ",
			length(idx),
			" of ",
			length(v),
			" entries "
		)
		worst <- signif(min(v[idx]), 3)
		if (fatal) {
			# Sentence-cased inline (and index cap above kept inline) so
			# `test-cluster_floor.R`'s A5c formals pin set stays fixed.
			subject_cap <- paste0(
				toupper(substring(subject, 1L, 1L)),
				substring(subject, 2L)
			)
			stop(structure(
				list(
					message = paste0(
						subject_cap,
						" on the covariance diagonal is catastrophically ",
						"negative",
						where,
						"below ",
						err_threshold,
						" (indices ",
						shown,
						"; most negative ",
						worst,
						"). This indicates a bug or severe numerical ",
						"breakdown. ",
						if (is.null(remedy)) "" else remedy,
						"Please file an issue at ",
						"https://github.com/gregfaletto/fetwfePackage/issues."
					),
					call = NULL
				),
				class = c(
					"fetwfe_negative_variance_catastrophic",
					"error",
					"condition"
				)
			))
		}
		warning(structure(
			list(
				message = paste0(
					"Negative ",
					subject,
					" on the covariance diagonal",
					where,
					"clipped to 0 (indices ",
					shown,
					"; most negative ",
					worst,
					"). If the magnitude is non-trivial this may indicate ",
					"numerical instability or a regression."
				),
				call = NULL
			),
			class = c(
				"fetwfe_negative_variance_floored",
				"warning",
				"condition"
			)
		))
	}
	pmax(v, 0)
}


# Floors only the diagonal of a cluster-sandwich quadratic-form matrix
# (off-diagonals can take either sign). Takes the quadratic form directly as
# `M`, with two formals and naming no threshold, so `test-cluster_floor.R`'s
# lexical checks (A1, A5a arity, A5b threshold) apply unchanged.
#
# @param M numeric matrix -- the cluster-sandwich quadratic form.
# @param site character scalar -- short site identifier for the message.
# @return `M` with its diagonal floored at zero.
# @keywords internal
#' @noRd
.floor_cluster_quad_diag <- function(M, site) {
	# Guard against scalars (`diag(5)` builds a 5x5 identity matrix). Uses
	# `stop()` rather than a silent pass-through so a scalar cannot silently
	# bypass the floor and diagnostic; plain unclassed `stop()` on purpose
	# because a non-matrix is a caller bug, not a variance diagnostic, so
	# `.fit_band_for_family()` must not re-raise it.
	if (length(dim(M)) != 2L) {
		stop(
			".floor_cluster_quad_diag() requires a two-dimensional matrix ",
			"but was given a ",
			class(M)[1],
			" of length ",
			length(M),
			" at site '",
			site,
			"'; this is a bug in fetwfe, not a property of your data. ",
			"Please file an issue at ",
			"https://github.com/gregfaletto/fetwfePackage/issues.",
			call. = FALSE
		)
	}
	diag(M) <- .floor_psd_diag_core(
		diag(M),
		site,
		"cluster-sandwich quadratic form"
	)
	M
}


# Vectorized floor for model-based variances (subject "variance",
# not a sandwich form). Outside `test-cluster_floor.R`'s `.clf_floor_fns`; see
# that file's `WHAT GETS THROUGH` list.
#
# @param v numeric vector or scalar -- model-based variance to floor.
# @param site character scalar -- short site identifier for the message.
# @param remedy see `.floor_cohort_prob_var()`.
# @return `pmax(v, 0)`.
# @keywords internal
#' @noRd
.floor_variance_diag <- function(v, site, remedy = NULL) {
	.floor_psd_diag_core(v, site, "variance", remedy = remedy)
}


# Vectorized floor for cohort-probability variance (`att_var_2` / `Sigma_2`).
# Handles both vector and scalar sites (`att_var_2` is the K = 1 case of
# `diag(Sigma_2)`). Aggregation is per call, not per fit, so looped callers
# (`.event_study_var2()`) may emit multiple conditions in one fit.
#
# `remedy` MUST stay defaulted (`NULL`): an undefaulted `remedy` is only forced
# inside `if (fatal)` and at the `Sigma_2` site would raise an unclassed
# missing-argument error inside `.fit_band_for_family()`'s `tryCatch()`,
# silently degrading the band to pointwise (`force(remedy)` does not fix it:
# it raises the same unclassed error inside the same region). Outside
# `test-cluster_floor.R`'s `.clf_floor_fns` (#478).
#
# @param v numeric vector or scalar -- cohort-probability variance to floor.
# @param site character scalar -- short site identifier for the message.
# @param remedy character scalar or NULL (default NULL); pass
#   `.SIMULTANEOUS_BAND_REMEDY_MSG` at simultaneous-band sites.
# @return `pmax(v, 0)`.
# @keywords internal
#' @noRd
.floor_cohort_prob_var <- function(v, site, remedy = NULL) {
	.floor_psd_diag_core(
		v,
		site,
		"cohort-probability variance",
		remedy = remedy
	)
}
