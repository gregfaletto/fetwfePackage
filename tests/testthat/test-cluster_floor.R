library(testthat)
library(fetwfe)

# Unit tests and namespace-AST guardrail for the variance-floor family:
# `.floor_cluster_quad()`, `.floor_cluster_quad_diag()`, `.floor_variance_diag()`,
# `.floor_cohort_prob_var()`, and `.floor_psd_diag_core()`. Behavioral tests for
# the matrix and cohort-probability floors live in
# `test-matrix-floor-conditions-470.R` and `test-cohort-prob-floor-474.R`.
# Guardrail scope: walks the installed package namespace AST (so it runs under
# `R CMD check`). Cluster-sandwich quadratic forms must appear literally inside a
# recognized floor call (`.clf_floor_fns`) in the same expression. Expected sets
# are literals -- never regenerate them from failure output.
# WHAT GETS THROUGH (lexical guardrail boundary):
#   * Extra unfloored forms inside an already-listed function via a helper whose
#     formal is not `sandwich_full`, or non-symbol aliases (slices, lists, `assign()`).
#   * Decoy floor calls on degenerate inputs, discarded results, or operand sanitizers.
#   * `.floor_variance_diag()` and `.floor_cohort_prob_var()`, both outside
#     `.clf_floor_fns` (A5b's threshold-name scan still covers their call sites).
#   * Condition suppression > 1 frame up (e.g. `.fit_band_for_family()`'s band
#     capture/re-raise, tested behaviorally in the two files above).

# --- Unit tests on the scalar helper -----------------------------------------

test_that(".floor_cluster_quad returns positive values unchanged", {
	expect_equal(fetwfe:::.floor_cluster_quad(0.5, "test"), 0.5)
	expect_equal(fetwfe:::.floor_cluster_quad(1e-12, "test"), 1e-12)
	expect_equal(fetwfe:::.floor_cluster_quad(100, "test"), 100)
})

test_that(".floor_cluster_quad returns 0 unchanged", {
	expect_equal(fetwfe:::.floor_cluster_quad(0, "test"), 0)
})

test_that(".floor_cluster_quad silently floors FP-noise negatives to 0", {
	expect_silent(out1 <- fetwfe:::.floor_cluster_quad(-1e-15, "test"))
	expect_equal(out1, 0)
	expect_silent(out2 <- fetwfe:::.floor_cluster_quad(-1e-11, "test"))
	expect_equal(out2, 0)
	# Strict `<` at warn_threshold: -1e-10 is still silent.
	expect_silent(out3 <- fetwfe:::.floor_cluster_quad(-1e-10, "test"))
	expect_equal(out3, 0)
})

test_that(".floor_cluster_quad warns on warning-range negatives", {
	expect_warning(
		out <- fetwfe:::.floor_cluster_quad(-1e-8, "test_site"),
		"Negative cluster-sandwich quadratic form"
	)
	expect_equal(out, 0)
	expect_warning(
		fetwfe:::.floor_cluster_quad(-1e-8, "test_site"),
		"test_site"
	)
	# Just inside err_threshold still warns.
	expect_warning(
		out_boundary <- fetwfe:::.floor_cluster_quad(-0.999, "test"),
		"Negative cluster-sandwich quadratic form"
	)
	expect_equal(out_boundary, 0)
})

test_that(".floor_cluster_quad errors on catastrophic negatives", {
	expect_error(
		fetwfe:::.floor_cluster_quad(-2, "test_site"),
		"catastrophically negative"
	)
	expect_error(
		fetwfe:::.floor_cluster_quad(-1.5, "another_site"),
		"another_site"
	)
	expect_error(
		fetwfe:::.floor_cluster_quad(-1000, "test"),
		"file an issue"
	)
})

test_that(".floor_cluster_quad pass-through on NA / multi-element / non-numeric", {
	expect_silent(out_na <- fetwfe:::.floor_cluster_quad(NA_real_, "test"))
	expect_true(is.na(out_na))
	expect_silent(out_vec <- fetwfe:::.floor_cluster_quad(c(-2, 1), "test"))
	expect_equal(out_vec, c(-2, 1))
	expect_silent(
		out_chr <- fetwfe:::.floor_cluster_quad("not_numeric", "test")
	)
	expect_equal(out_chr, "not_numeric")
	expect_silent(out_e <- fetwfe:::.floor_cluster_quad(numeric(0), "test"))
	expect_equal(out_e, numeric(0))
})

test_that(".floor_cluster_quad respects custom thresholds", {
	expect_warning(
		out <- fetwfe:::.floor_cluster_quad(
			-1e-12,
			"test",
			warn_threshold = -1e-13
		),
		"Negative cluster-sandwich quadratic form"
	)
	expect_equal(out, 0)
	expect_error(
		fetwfe:::.floor_cluster_quad(
			-0.5,
			"test",
			err_threshold = -0.1
		),
		"catastrophically negative"
	)
})

# --- Vectorized floor family unit tests --------------------------------------
# Message assertions use `fixed = TRUE` (templates contain regex metacharacters).

# Collect warnings of `class` (muffling only that class; errors propagate).
.clf_collect <- function(expr, class) {
	got <- list()
	withCallingHandlers(
		force(expr),
		condition = function(cnd) {
			if (inherits(cnd, class)) {
				got[[length(got) + 1L]] <<- cnd
				if (inherits(cnd, "warning")) {
					invokeRestart("muffleWarning")
				}
			}
		}
	)
	got
}

test_that(".floor_variance_diag leaves non-negative diagonals alone", {
	expect_silent(out <- fetwfe:::.floor_variance_diag(c(0.5, 1e-12, 100), "t"))
	expect_equal(out, c(0.5, 1e-12, 100))
	expect_silent(out0 <- fetwfe:::.floor_variance_diag(c(0, 0, 0), "t"))
	expect_equal(out0, c(0, 0, 0))
})

test_that(".floor_variance_diag silently floors FP-noise negatives", {
	expect_silent(
		out <- fetwfe:::.floor_variance_diag(c(1, -1e-15, -1e-11, -1e-10), "t")
	)
	# Strict `<` at warn_threshold.
	expect_equal(out, c(1, 0, 0, 0))
})

test_that(".floor_variance_diag warns once and names every offending index", {
	ws <- .clf_collect(
		out <- fetwfe:::.floor_variance_diag(
			c(1, -1e-8, 2, -3e-8, 3),
			"simultaneous_cis_impl/Sigma"
		),
		"fetwfe_negative_variance_floored"
	)
	expect_length(ws, 1L)
	msg <- conditionMessage(ws[[1]])
	expect_true(grepl("(indices 2, 4;", msg, fixed = TRUE))
	expect_true(grepl("2 of 5 entries clipped to 0", msg, fixed = TRUE))
	expect_true(grepl("most negative -3e-08", msg, fixed = TRUE))
	expect_true(grepl("site 'simultaneous_cis_impl/Sigma'", msg, fixed = TRUE))
	# Model-based diagonals use subject "variance", not the sandwich phrase.
	expect_true(grepl("Negative variance", msg, fixed = TRUE))
	expect_false(
		grepl("cluster-sandwich quadratic form", msg, fixed = TRUE)
	)
	expect_equal(out, c(1, 0, 2, 0, 3))
})

test_that(".floor_variance_diag errors on catastrophic negatives", {
	e <- tryCatch(
		fetwfe:::.floor_variance_diag(c(1, -2.4, -1e-8), "some_site"),
		error = function(e) e
	)
	expect_s3_class(e, "fetwfe_negative_variance_catastrophic")
	msg <- conditionMessage(e)
	# Error tier reports error-range indices only and sentence-cases subject.
	expect_true(grepl("Variance on the covariance diagonal", msg, fixed = TRUE))
	expect_true(grepl("1 of 3 entries below -1 (indices", msg, fixed = TRUE))
	expect_true(grepl("(indices 2;", msg, fixed = TRUE))
	expect_true(grepl("site 'some_site'", msg, fixed = TRUE))
	expect_true(grepl("file an issue", msg, fixed = TRUE))
	# The `ci_type` remedy appears only when the caller passes it.
	expect_false(grepl("ci_type", msg, fixed = TRUE))
	e_band <- tryCatch(
		fetwfe:::.floor_variance_diag(
			c(1, -2.4, -1e-8),
			"some_site",
			remedy = fetwfe:::.SIMULTANEOUS_BAND_REMEDY_MSG
		),
		error = function(e) e
	)
	expect_s3_class(e_band, "fetwfe_negative_variance_catastrophic")
	msg_band <- conditionMessage(e_band)
	# Remedy wording stays valid on direct `simultaneousCIs()` calls too
	# ("To obtain a fit without...", not "pass ci_type = ...").
	expect_true(grepl(
		"To obtain a fit without the simultaneous band, refit with ",
		msg_band,
		fixed = TRUE
	))
	expect_true(grepl("ci_type = \"pointwise\"", msg_band, fixed = TRUE))
	# Warning tier omits the remedy even when the caller passes it.
	ws <- .clf_collect(
		fetwfe:::.floor_variance_diag(
			c(1, -1e-8),
			"some_site",
			remedy = fetwfe:::.SIMULTANEOUS_BAND_REMEDY_MSG
		),
		"fetwfe_negative_variance_floored"
	)
	expect_false(grepl(
		"ci_type",
		conditionMessage(ws[[1]]),
		fixed = TRUE
	))
})

test_that(".floor_variance_diag propagates NA and passes non-numerics through", {
	expect_silent(out <- fetwfe:::.floor_variance_diag(c(NA, -1e-15, 2), "t"))
	expect_equal(out, c(NA, 0, 2))
	ws <- .clf_collect(
		fetwfe:::.floor_variance_diag(c(NA, -1e-8), "t"),
		"fetwfe_negative_variance_floored"
	)
	expect_length(ws, 1L)
	expect_true(
		grepl("(indices 2;", conditionMessage(ws[[1]]), fixed = TRUE)
	)
	expect_silent(out_chr <- fetwfe:::.floor_variance_diag("nope", "t"))
	expect_equal(out_chr, "nope")
	expect_silent(out_e <- fetwfe:::.floor_variance_diag(numeric(0), "t"))
	expect_equal(out_e, numeric(0))
})

test_that(".floor_cluster_quad_diag floors the diagonal and nothing else", {
	M <- matrix(c(-1e-8, -7, 3, 2), 2, 2)
	ws <- .clf_collect(
		out <- fetwfe:::.floor_cluster_quad_diag(
			M,
			"assemble_joint_cov_var1/Sigma_1"
		),
		"fetwfe_negative_variance_floored"
	)
	expect_length(ws, 1L)
	# Off-diagonals survive untouched (including negative ones).
	expect_equal(out[1, 2], 3)
	expect_equal(out[2, 1], -7)
	expect_equal(diag(out), c(0, 2))
	expect_true(grepl(
		"Negative cluster-sandwich quadratic form",
		conditionMessage(ws[[1]]),
		fixed = TRUE
	))
	expect_true(grepl(
		"site 'assemble_joint_cov_var1/Sigma_1'",
		conditionMessage(ws[[1]]),
		fixed = TRUE
	))
})

test_that(".floor_cluster_quad_diag passes through what it should", {
	P <- matrix(c(1, 0.5, 0.5, 0), 2, 2)
	expect_silent(outP <- fetwfe:::.floor_cluster_quad_diag(P, "t"))
	expect_equal(outP, P)
	expect_silent(
		outN <- fetwfe:::.floor_cluster_quad_diag(
			matrix(c(-1e-15, 1, 1, -1e-11), 2, 2),
			"t"
		)
	)
	expect_equal(diag(outN), c(0, 0))
	e <- tryCatch(
		fetwfe:::.floor_cluster_quad_diag(
			matrix(c(-2.14, 0, 0, 1), 2, 2),
			"assemble_joint_cov_var1/Sigma_1"
		),
		error = function(e) e
	)
	expect_s3_class(e, "fetwfe_negative_variance_catastrophic")
	# Error tier sentence-cases the subject, so lowercase literal does not match.
	expect_true(grepl(
		"Cluster-sandwich quadratic form on the covariance diagonal",
		conditionMessage(e),
		fixed = TRUE
	))
	expect_false(grepl(
		"Negative cluster-sandwich quadratic form",
		conditionMessage(e),
		fixed = TRUE
	))
	expect_match(conditionMessage(e), "ci_type = \"pointwise\"", fixed = TRUE)
	# Character matrix passes through unchanged.
	chr <- matrix(letters[1:4], 2, 2)
	expect_silent(out_chr <- fetwfe:::.floor_cluster_quad_diag(chr, "t"))
	expect_identical(out_chr, chr)
})

test_that(".floor_cluster_quad_diag REJECTS a non-matrix argument", {
	# Non-matrix is a caller bug (`diag(5)` builds a 5x5 identity instead of
	# reading a diagonal).
	expect_error(
		fetwfe:::.floor_cluster_quad_diag(5, "t"),
		"requires a two-dimensional matrix",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.floor_cluster_quad_diag(-3.7, "probe_att_var1"),
		"site 'probe_att_var1'",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.floor_cluster_quad_diag(c(1, 2, 3), "t"),
		"numeric of length 3",
		fixed = TRUE
	)
	# Deliberately unclassed so `.fit_band_for_family()` does not re-raise it
	# as a variance diagnostic.
	e <- tryCatch(
		fetwfe:::.floor_cluster_quad_diag(5, "t"),
		error = function(e) e
	)
	expect_identical(class(e), c("simpleError", "error", "condition"))
})

test_that("both tiers of the vectorized family carry their condition class", {
	# Shared classes let `.fit_band_for_family()` handle both wrappers uniformly.
	w_mat <- .clf_collect(
		fetwfe:::.floor_cluster_quad_diag(matrix(c(-1e-8, 0, 0, 1), 2, 2), "t"),
		"fetwfe_negative_variance_floored"
	)[[1]]
	w_vec <- .clf_collect(
		fetwfe:::.floor_variance_diag(-1e-8, "t"),
		"fetwfe_negative_variance_floored"
	)[[1]]
	for (w in list(w_mat, w_vec)) {
		expect_identical(
			class(w),
			c("fetwfe_negative_variance_floored", "warning", "condition")
		)
	}
	e_mat <- tryCatch(
		fetwfe:::.floor_cluster_quad_diag(matrix(c(-2, 0, 0, 1), 2, 2), "t"),
		error = function(e) e
	)
	e_vec <- tryCatch(
		fetwfe:::.floor_variance_diag(-2, "t"),
		error = function(e) e
	)
	for (e in list(e_mat, e_vec)) {
		expect_identical(
			class(e),
			c(
				"fetwfe_negative_variance_catastrophic",
				"error",
				"condition"
			)
		)
	}
})

test_that(".floor_psd_diag_core caps the rendered index list", {
	# Large K caps the rendered index list to keep condition messages bounded.
	ws <- .clf_collect(
		fetwfe:::.floor_psd_diag_core(rep(-1e-8, 25), "t", "variance"),
		"fetwfe_negative_variance_floored"
	)
	msg <- conditionMessage(ws[[1]])
	expect_true(grepl("25 of 25 entries", msg, fixed = TRUE))
	expect_true(grepl(
		"indices 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, ...",
		msg,
		fixed = TRUE
	))
	expect_false(grepl("11", msg, fixed = TRUE))
	expect_lt(nchar(msg), 400L)
})

test_that(".floor_psd_diag_core respects custom thresholds", {
	ws <- .clf_collect(
		fetwfe:::.floor_psd_diag_core(
			-1e-12,
			"t",
			"variance",
			warn_threshold = -1e-13
		),
		"fetwfe_negative_variance_floored"
	)
	expect_length(ws, 1L)
	expect_s3_class(
		tryCatch(
			fetwfe:::.floor_psd_diag_core(
				-0.5,
				"t",
				"variance",
				err_threshold = -0.1
			),
			error = function(e) e
		),
		"fetwfe_negative_variance_catastrophic"
	)
})

# --- Namespace-AST guardrail -------------------------------------------------
# Uses package-agnostic `.ns_*` AST primitives from `helper-namespace-inspect.R`.

.clf_quad_ops <- c("%*%", "crossprod", "tcrossprod")

# Recognized cluster-sandwich floor functions (A10 pins per-site pairing).
.clf_floor_fns <- c(".floor_cluster_quad", ".floor_cluster_quad_diag")

# Condition-suppressing calls disallowed around a floor call or its caller.
.clf_suppressors <- c(
	"suppressWarnings",
	"suppressMessages",
	"try",
	"tryCatch",
	"withCallingHandlers"
)

# Wrappers allowed between a floor call and its quadratic form (blocks e.g.
# `abs()`, which turns negative forms positive and silences diagnostics).
.clf_transparent <- c("as.numeric", "drop", "(", "as.vector", "unname")

.clf_any_ancestor <- function(ancestors, fn) {
	for (a in ancestors) {
		if (.ns_is_call_to(a, fn)) {
			return(TRUE)
		}
	}
	FALSE
}

# Unwraps `::` / `:::` via `.ns_callee_name()` so A10 and first-formal lookup
# treat qualified and bare calls identically.
.clf_callee_name <- function(cl) {
	.ns_callee_name(cl)
}

# Resolve a floor callee's first formal name (`q` vs `M`) from the namespace.
.clf_floor_first_formal <- function(floor_call) {
	nm <- .clf_callee_name(floor_call)
	if (is.na(nm)) {
		return(NULL)
	}
	ns <- asNamespace("fetwfe")
	if (!exists(nm, envir = ns, inherits = FALSE)) {
		return(NULL)
	}
	f <- get(nm, envir = ns, inherits = FALSE)
	if (!is.function(f)) {
		return(NULL)
	}
	fmls <- names(formals(f))
	if (length(fmls) == 0L) {
		return(NULL)
	}
	fmls[[1]]
}

# Extract the floored expression by explicit first-formal name or first positional arg.
.clf_floor_q_arg <- function(floor_call) {
	args <- as.list(floor_call)[-1]
	if (length(args) == 0L) {
		return(NULL)
	}
	nms <- names(args)
	if (is.null(nms)) {
		nms <- rep("", length(args))
	}
	first_formal <- .clf_floor_first_formal(floor_call)
	if (!is.null(first_formal) && first_formal %in% nms) {
		return(args[[which(nms == first_formal)[1]]])
	}
	positional <- which(nms == "")
	if (length(positional) == 0L) {
		return(NULL)
	}
	args[[positional[1]]]
}

# Index of innermost recognized floor call in `ancestors` (outermost-first), or NA.
.clf_floor_ancestor_index <- function(ancestors) {
	hit <- NA_integer_
	for (i in seq_along(ancestors)) {
		if (.ns_is_call_to(ancestors[[i]], .clf_floor_fns)) {
			hit <- i
		}
	}
	hit
}

# Check that only `.clf_transparent` wrappers sit between `node` and the floor's
# first arg. Returns TRUE if unfloored (A1 owns unfloored forms).
.clf_reaches_floor_cleanly <- function(ancestors, node, floor_idx) {
	if (is.na(floor_idx)) {
		return(TRUE)
	}
	floor_call <- ancestors[[floor_idx]]
	between <- if (floor_idx < length(ancestors)) {
		ancestors[(floor_idx + 1L):length(ancestors)]
	} else {
		list()
	}
	for (a in between) {
		if (!.ns_is_call_to(a, .clf_transparent)) {
			return(FALSE)
		}
	}
	chain_head <- if (length(between) > 0L) between[[1]] else node
	q_arg <- .clf_floor_q_arg(floor_call)
	!is.null(q_arg) && identical(q_arg, chain_head)
}

# Monotone fixed-point symbol aliases of `sandwich_full` (intentionally
# over-approximates rather than risking a false negative).
.clf_alias_symbols <- function(code_exprs) {
	aliases <- "sandwich_full"
	repeat {
		found <- aliases
		for (code in code_exprs) {
			.ns_walk_ast(code, function(node, ancestors) {
				if (
					.ns_is_call_to(node, c("<-", "=", "<<-")) &&
						length(node) == 3L &&
						is.symbol(node[[2]]) &&
						is.symbol(node[[3]]) &&
						as.character(node[[3]]) %in% found
				) {
					found <<- union(found, as.character(node[[2]]))
				}
			})
		}
		if (setequal(found, aliases)) {
			break
		}
		aliases <- found
	}
	aliases
}

# Collect outermost cluster-sandwich quadratic forms (`$sites`, avoiding
# double-counting chains like `t(a) %*% B %*% a`) and floor calls (`$floor_calls`).
.clf_scan <- function(fns) {
	sites <- list()
	floor_calls <- list()
	for (nm in names(fns)) {
		code_exprs <- .ns_code_exprs(fns[[nm]])
		if (length(code_exprs) == 0L) {
			next
		}
		aliases <- .clf_alias_symbols(code_exprs)
		quad_nodes <- list()
		call_nodes <- list()
		for (code in code_exprs) {
			.ns_walk_ast(code, function(node, ancestors) {
				if (
					.ns_is_call_to(node, .clf_quad_ops) &&
						.ns_subtree_has_symbol(node, aliases)
				) {
					quad_nodes[[length(quad_nodes) + 1L]] <<- list(
						node = node,
						ancestors = ancestors
					)
				}
				if (.ns_is_call_to(node, .clf_floor_fns)) {
					call_nodes[[length(call_nodes) + 1L]] <<- list(
						node = node,
						ancestors = ancestors
					)
				}
			})
		}
		for (quad in quad_nodes) {
			n_anc <- length(quad$ancestors)
			parent <- if (n_anc > 0L) quad$ancestors[[n_anc]] else NULL
			if (
				!is.null(parent) &&
					.ns_is_call_to(parent, .clf_quad_ops) &&
					.ns_subtree_has_symbol(parent, aliases)
			) {
				next
			}
			floor_idx <- .clf_floor_ancestor_index(quad$ancestors)
			sites[[length(sites) + 1L]] <- list(
				fn = nm,
				floored = !is.na(floor_idx),
				judged = .clf_reaches_floor_cleanly(
					quad$ancestors,
					quad$node,
					floor_idx
				),
				text = paste(deparse(quad$node), collapse = " ")
			)
		}
		for (cl in call_nodes) {
			q_arg <- .clf_floor_q_arg(cl$node)
			carries_form <- FALSE
			if (!is.null(q_arg)) {
				.ns_walk_ast(q_arg, function(node, ancestors) {
					if (
						.ns_is_call_to(node, .clf_quad_ops) &&
							.ns_subtree_has_symbol(node, aliases)
					) {
						carries_form <<- TRUE
					}
				})
			}
			floor_calls[[length(floor_calls) + 1L]] <- list(
				fn = nm,
				callee = .clf_callee_name(cl$node),
				nargs = length(cl$node) - 1L,
				carries_form = carries_form,
				suppressed = .clf_any_ancestor(
					cl$ancestors,
					.clf_suppressors
				)
			)
		}
	}
	list(sites = sites, floor_calls = floor_calls)
}

test_that("every cluster-sandwich floor routes through .floor_cluster_quad", {
	bodies <- .ns_deparsed_code("fetwfe")
	fns <- .ns_functions("fetwfe")
	scanned <- .clf_scan(fns)

	# --- A1: every collected sandwich quadratic form is floored in place ---
	# Non-vacuous via A4 (which pins the literal floor-call inventory).
	expected_unfloored <- character(0)
	unfloored <- sort(unique(vapply(
		Filter(function(s) !s$floored, scanned$sites),
		`[[`,
		character(1),
		"fn"
	)))
	expect_setequal(unfloored, expected_unfloored)

	# --- A8: floored form reaches floor unaltered (only .clf_transparent) --
	sanitized <- sort(unique(vapply(
		Filter(function(site) !site$judged, scanned$sites),
		`[[`,
		character(1),
		"fn"
	)))
	expect_setequal(sanitized, character(0))

	# --- A9: every floor call carries a real sandwich form (no decoys) -----
	decoys <- sort(unique(vapply(
		Filter(function(fc) !fc$carries_form, scanned$floor_calls),
		`[[`,
		character(1),
		"fn"
	)))
	expect_setequal(decoys, character(0))

	# --- A2: per-site label coverage, exactly once -------------------------
	# Quote-anchored `gregexpr()` counts occurrences (`sum(grepl())` collapses
	# two calls on one deparsed line; unanchored labels match prefix extensions).
	expected_labels <- c(
		"getTeResultsOLS/att_var_1",
		"getTeResults2/att_var_1",
		"getCohortATTsFinal/cohort_te_se",
		"event_study/var_1_e",
		"cohort_time_atts/var_1",
		"assemble_joint_cov_var1/Sigma_1"
	)
	all_body_text <- paste(unlist(bodies), collapse = " ")
	label_counts <- vapply(
		expected_labels,
		function(lbl) {
			hits <- gregexpr(
				paste0('"', lbl, '"'),
				all_body_text,
				fixed = TRUE
			)[[1]]
			if (hits[[1]] == -1L) 0L else length(hits)
		},
		integer(1)
	)
	# `sprintf()` returns `character(0)` on empty input (`paste0()` recycles).
	off <- label_counts != 1L
	wrong_counts <- sprintf(
		"%s (%d occurrences)",
		expected_labels[off],
		label_counts[off]
	)
	expect_setequal(wrong_counts, character(0))

	# --- A3: no bare max(... sandwich_full ..., 0) -------------------------
	# Scan per expression so adjacency across functions or defaults cannot match.
	bare_max_re <- "max\\(.{0,300}sandwich_full.{0,200}?,\\s*0\\)"
	bare_max_fns <- sort(names(fns)[vapply(
		fns,
		function(f) {
			any(vapply(
				.ns_code_exprs(f),
				function(e) {
					txt <- paste(
						deparse(e, control = c("keepInteger", "keepNA")),
						collapse = " "
					)
					grepl(bare_max_re, txt, perl = TRUE)
				},
				logical(1)
			))
		},
		logical(1)
	)])
	expect_setequal(bare_max_fns, character(0))

	# --- A4: floor-call inventory (exact literal set) ----------------------
	expected_floor_call_fns <- c(
		".assemble_joint_cov_var1",
		".compute_att_var1",
		".event_study_core",
		"cohortTimeATTs",
		"getCohortATTsFinal"
	)
	floor_call_fns <- sort(unique(vapply(
		scanned$floor_calls,
		`[[`,
		character(1),
		"fn"
	)))
	expect_setequal(floor_call_fns, expected_floor_call_fns)

	# --- A10: owner -> floor callee pairing --------------------------------
	# `.floor_cluster_quad()` (scalar) and `.floor_cluster_quad_diag()` (matrix)
	# are not interchangeable; pin each site's callee explicitly.
	expected_floor_callees <- c(
		".assemble_joint_cov_var1 -> .floor_cluster_quad_diag",
		".compute_att_var1 -> .floor_cluster_quad",
		".event_study_core -> .floor_cluster_quad",
		"cohortTimeATTs -> .floor_cluster_quad",
		"getCohortATTsFinal -> .floor_cluster_quad"
	)
	floor_callees <- sort(unique(vapply(
		scanned$floor_calls,
		function(fc) paste0(fc$fn, " -> ", fc$callee),
		character(1)
	)))
	expect_setequal(floor_callees, expected_floor_callees)

	# --- A6: sandwich_full mention inventory (exact literal set) -----------
	# Catches new functions reaching `sandwich_full` via slices, lists, `assign()`,
	# or a formal of that name (which A1 misses), and listed ones dropping it.
	expected_sandwich_fns <- c(
		".assemble_cluster_robust_sandwich",
		".assemble_joint_cov_var1",
		".compute_att_var1",
		".event_study_core",
		".ols_estimator_core",
		".recompute_gram_and_sandwich",
		".simultaneous_cis_impl",
		"betwfe_core",
		"cohortTimeATTs",
		"fetwfe_core",
		"getCohortATTsFinal",
		"getTeResults2",
		"getTeResultsOLS"
	)
	sandwich_fns <- sort(names(bodies)[vapply(
		bodies,
		function(x) any(grepl("sandwich_full", x, fixed = TRUE)),
		logical(1)
	)])
	expect_setequal(sandwich_fns, expected_sandwich_fns)

	# --- A7: no condition suppression around a floor call -----------------
	suppressed_fns <- sort(unique(vapply(
		Filter(function(fc) fc$suppressed, scanned$floor_calls),
		`[[`,
		character(1),
		"fn"
	)))
	expect_setequal(suppressed_fns, character(0))

	# --- A7b: no condition suppression around a floor caller (1 frame up) --
	wrapped_callers <- character(0)
	for (nm in names(fns)) {
		for (code in .ns_code_exprs(fns[[nm]])) {
			.ns_walk_ast(code, function(node, ancestors) {
				if (
					.ns_is_call_to(node, .clf_suppressors) &&
						.ns_subtree_has_symbol(node, expected_floor_call_fns)
				) {
					wrapped_callers <<- union(wrapped_callers, nm)
				}
			})
		}
	}
	expect_setequal(sort(wrapped_callers), character(0))
})

test_that("no call site neuters .floor_cluster_quad's diagnostic contract", {
	bodies <- .ns_deparsed_code("fetwfe")
	scanned <- .clf_scan(.ns_functions("fetwfe"))

	# --- A5a: 2-arg arity blocks positional threshold overrides ------------
	bad_arity <- vapply(
		Filter(function(fc) fc$nargs != 2L, scanned$floor_calls),
		function(fc) paste0(fc$fn, " (", fc$nargs, " args)"),
		character(1)
	)
	expect_setequal(bad_arity, character(0))

	# --- A5b: no named threshold overrides (covers all floor helpers) ------
	# Only the two helpers carrying default thresholds may name them.
	threshold_fns <- sort(names(bodies)[vapply(
		bodies,
		function(x) {
			any(grepl("err_threshold", x, fixed = TRUE)) ||
				any(grepl("warn_threshold", x, fixed = TRUE))
		},
		logical(1)
	)])
	expect_setequal(
		threshold_fns,
		c(".floor_cluster_quad", ".floor_psd_diag_core")
	)

	# --- A5c: floor-family formals pinned by name --------------------------
	# Pins every helper in the floor family by name to catch opt-out formals
	# (e.g. `diagnose = TRUE`, passed `FALSE` at one site); defaults are tested
	# above and `.floor_cohort_prob_var()`'s body in `test-cohort-prob-floor-474.R`.
	expect_identical(
		paste(names(formals(fetwfe:::.floor_cluster_quad)), collapse = ", "),
		"q, site, err_threshold, warn_threshold"
	)
	expect_identical(
		paste(names(formals(fetwfe:::.floor_psd_diag_core)), collapse = ", "),
		"v, site, subject, err_threshold, warn_threshold, remedy"
	)
	expect_identical(
		paste(
			names(formals(fetwfe:::.floor_cluster_quad_diag)),
			collapse = ", "
		),
		"M, site"
	)
	expect_identical(
		paste(names(formals(fetwfe:::.floor_variance_diag)), collapse = ", "),
		"v, site, remedy"
	)
	expect_identical(
		paste(
			names(formals(fetwfe:::.floor_cohort_prob_var)),
			collapse = ", "
		),
		"v, site, remedy"
	)
})

# --- A11: reachability from `.fit_band_for_family()`'s protected region ------
# `.floor_cluster_quad()`'s conditions stay unclassed only because none of its
# call sites is reachable from `.simultaneous_cis_impl()`, the sole package call
# inside `.fit_band_for_family()`'s `tryCatch()`.

# Call-head edges only (scanning strings creates phantom edges like `"fetwfe"`).
.clf_call_edges <- function(fns) {
	nms <- names(fns)
	lapply(fns, function(f) {
		out <- character(0)
		for (code in .ns_code_exprs(f)) {
			.ns_walk_ast(code, function(node, ancestors) {
				if (is.call(node)) {
					nm <- .clf_callee_name(node)
					if (!is.na(nm) && nm %in% nms) {
						out <<- c(out, nm)
					}
				}
			})
		}
		unique(out)
	})
}

.clf_reachable_from <- function(edges, seed) {
	seen <- seed
	frontier <- seed
	while (length(frontier) > 0L) {
		nxt <- setdiff(
			unique(unlist(edges[intersect(frontier, names(edges))])),
			seen
		)
		seen <- c(seen, nxt)
		frontier <- nxt
	}
	sort(seen)
}

test_that("no .floor_cluster_quad() site is reachable from the protected region", {
	fns <- .ns_functions("fetwfe")
	edges <- .clf_call_edges(fns)
	reachable <- .clf_reachable_from(edges, ".simultaneous_cis_impl")

	scalar_callers <- sort(unique(vapply(
		Filter(
			function(fc) identical(fc$callee, ".floor_cluster_quad"),
			.clf_scan(fns)$floor_calls
		),
		`[[`,
		character(1),
		"fn"
	)))

	# Non-vacuity and positive control: walk reaches `.floor_cluster_quad_diag()`.
	expect_gt(length(scalar_callers), 0L)
	expect_gt(length(reachable), 1L)
	expect_true(".assemble_joint_cov_var1" %in% reachable)
	expect_true(".floor_cluster_quad_diag" %in% reachable)

	# --- A11: no scalar floor site reachable from protected region ---------
	# If this fails, class `.floor_cluster_quad()`'s conditions and re-raise them
	# in `.fit_band_for_family()`.
	expect_setequal(intersect(reachable, scalar_callers), character(0))

	# --- A12: no unmodeled dynamic or S3 dispatch in reachable set ---------
	# Guards against runtime calls (like `.call_te()`'s `eval()`) or S3 generics
	# hiding edges from A11's call-head walk. Among reachable functions, only
	# `.build_propensity_if()` uses one (`do.call(rbind, blocks)`).
	dyn_verbs <- c(
		"eval",
		"evalq",
		"do.call",
		"match.fun",
		"get",
		"get0",
		"mget",
		"Recall",
		"getFromNamespace",
		"getExportedValue",
		"UseMethod",
		"NextMethod"
	)
	dynamic_dispatchers <- sort(Filter(
		function(nm) {
			hit <- FALSE
			for (code in .ns_code_exprs(fns[[nm]])) {
				.ns_walk_ast(code, function(node, ancestors) {
					if (.ns_is_call_to(node, dyn_verbs)) {
						hit <<- TRUE
					}
				})
			}
			hit
		},
		reachable
	))
	expect_setequal(dynamic_dispatchers, ".build_propensity_if")
})

# --- Integration smoke test --------------------------------------------------

test_that("cluster-SE fit on well-conditioned data does not trigger the diagnostic", {
	set.seed(2026)
	coefs <- genCoefs(
		G = 3,
		T = 5,
		density = 0.5,
		eff_size = 1,
		d = 1,
		seed = 2026
	)
	sim <- simulateData(
		coefs,
		N = 80,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 2026
	)
	# Filter on condition class for the vectorized/cohort-prob families, plus the
	# phrase for the unclassed scalar helper.
	withCallingHandlers(
		res <- fetwfeWithSimulatedData(sim, q = 0.5, se_type = "cluster"),
		warning = function(w) {
			msg <- conditionMessage(w)
			if (
				inherits(w, "fetwfe_negative_variance_floored") ||
					grepl("cluster-sandwich quadratic form", msg, fixed = TRUE)
			) {
				stop(
					"Unexpected floor-family warning on well-conditioned data: ",
					msg
				)
			}
			invokeRestart("muffleWarning")
		}
	)
	expect_true(!is.null(res$att_se))
	expect_true(is.finite(res$att_se))
})
