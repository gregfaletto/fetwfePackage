# Doc-vs-live @return slot parity, @examples checks, and cross-class slot
# inventory checks.

# Prefer source-tree man/ in dev; fall back to installed Rd under R CMD check.

.get_rd_db <- function() {
	here <- normalizePath(getwd(), mustWork = FALSE)
	for (i in 1:6) {
		if (
			file.exists(file.path(here, "DESCRIPTION")) &&
				dir.exists(file.path(here, "man"))
		) {
			return(tools::Rd_db(dir = here))
		}
		parent <- dirname(here)
		if (parent == here) {
			break
		}
		here <- parent
	}
	tools::Rd_db(package = "fetwfe")
}

# Extract all \item{KEY} names under \value{}, splitting comma-separated keys.
.extract_value_items <- function(rd) {
	value_idx <- which(sapply(
		rd,
		function(n) identical(attr(n, "Rd_tag"), "\\value")
	))
	if (length(value_idx) == 0L) {
		return(character(0))
	}
	value_node <- rd[[value_idx[1L]]]
	result <- character(0)
	walker <- function(node) {
		if (is.list(node)) {
			tag <- attr(node, "Rd_tag")
			if (identical(tag, "\\item") && length(node) >= 1L) {
				key_block <- node[[1L]]
				key <- paste(
					unlist(lapply(key_block, as.character)),
					collapse = ""
				)
				result <<- c(result, key)
			}
			for (child in node) {
				walker(child)
			}
		}
	}
	walker(value_node)
	unique(trimws(unlist(strsplit(result, ","))))
}

# Direct top-level \item{} children only (does not recurse into $internal).
.extract_top_level_value_items <- function(rd) {
	value_idx <- which(sapply(
		rd,
		function(n) identical(attr(n, "Rd_tag"), "\\value")
	))
	if (length(value_idx) == 0L) {
		return(character(0))
	}
	keys <- character(0)
	for (child in rd[[value_idx[1L]]]) {
		if (
			is.list(child) &&
				identical(attr(child, "Rd_tag"), "\\item") &&
				length(child) >= 1L
		) {
			keys <- c(
				keys,
				paste(unlist(lapply(child[[1L]], as.character)), collapse = "")
			)
		}
	}
	trimws(unlist(strsplit(keys, ",")))
}

test_that("public estimator @return blocks match live names()", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 0,
		density = 0.5,
		eff_size = 1,
		seed = 20260517
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 20260517
	)

	fit_f <- fetwfeWithSimulatedData(sim, q = 0.5, lambda_selection = "bic")
	fit_e <- etwfeWithSimulatedData(sim)
	fit_b <- betwfeWithSimulatedData(sim, q = 0.5, lambda_selection = "bic")
	fit_t <- twfeCovsWithSimulatedData(sim)

	cases <- list(
		list("fetwfe", function() fit_f),
		list("fetwfeWithSimulatedData", function() fit_f),
		list("etwfe", function() fit_e),
		list("etwfeWithSimulatedData", function() fit_e),
		list("betwfe", function() fit_b),
		list("betwfeWithSimulatedData", function() fit_b),
		list("twfeCovs", function() fit_t),
		list("twfeCovsWithSimulatedData", function() fit_t),
		list("genCoefs", function() coefs),
		list("getTes", function() getTes(coefs)),
		list("simulateData", function() sim)
	)

	db <- .get_rd_db()
	for (case in cases) {
		fn_name <- case[[1]]
		res <- suppressWarnings(case[[2]]())
		live <- names(res)
		if ("internal" %in% live) {
			live <- c(live, names(res$internal))
		}
		rd_key <- paste0(fn_name, ".Rd")
		expect_true(
			rd_key %in% names(db),
			info = paste0("Missing Rd entry in db: ", rd_key)
		)
		doc <- .extract_value_items(db[[rd_key]])
		missing <- setdiff(live, doc)
		extra <- setdiff(doc, live)
		expect_true(
			length(missing) == 0,
			info = paste0(
				fn_name,
				": ",
				length(missing),
				" slot(s) in live names() but missing from @return: ",
				paste(missing, collapse = ", ")
			)
		)
		expect_true(
			length(extra) == 0,
			info = paste0(
				fn_name,
				": ",
				length(extra),
				" slot(s) documented but not in live names(): ",
				paste(extra, collapse = ", ")
			)
		)
	}
})

# Top-level only: .extract_value_items() uses unique() and $internal is
# documented twice intentionally.
test_that("public estimator @return blocks contain no duplicate \\item names (#206)", {
	db <- .get_rd_db()
	rd_keys <- c(
		"fetwfe.Rd",
		"fetwfeWithSimulatedData.Rd",
		"etwfe.Rd",
		"etwfeWithSimulatedData.Rd",
		"betwfe.Rd",
		"betwfeWithSimulatedData.Rd",
		"twfeCovs.Rd",
		"twfeCovsWithSimulatedData.Rd"
	)
	for (rd_key in rd_keys) {
		raw <- .extract_top_level_value_items(db[[rd_key]])
		dups <- unique(raw[duplicated(raw)])
		expect_true(
			length(dups) == 0L,
			info = paste0(
				rd_key,
				" documents these @return \\item(s) more than once: ",
				paste(dups, collapse = ", ")
			)
		)
	}
})

test_that("every exported function has an @examples block", {
	exports <- sort(getNamespaceExports("fetwfe"))
	db <- .get_rd_db()
	for (fn in exports) {
		rd_key <- paste0(fn, ".Rd")
		expect_true(
			rd_key %in% names(db),
			info = paste0("Missing Rd entry for exported function: ", fn)
		)
		if (rd_key %in% names(db)) {
			rd <- db[[rd_key]]
			has_examples <- any(sapply(
				rd,
				function(n) identical(attr(n, "Rd_tag"), "\\examples")
			))
			expect_true(
				has_examples,
				info = paste0(
					fn,
					": exported but man/",
					fn,
					".Rd has no \\examples block. ",
					"Public functions require examples."
				)
			)
		}
	}
})

test_that("cross-class slot inventory matches the documented divergence table", {
	DIVERGENT_SLOTS <- list(
		"att_selected" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only the selection-based (bridge-penalty) estimators perform selection."
		),
		"lambda.max" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only bridge-penalty estimators have a lambda regularization path."
		),
		"lambda.max_model_size" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only bridge-penalty estimators have a lambda regularization path."
		),
		"lambda.min" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only bridge-penalty estimators have a lambda regularization path."
		),
		"lambda.min_model_size" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only bridge-penalty estimators have a lambda regularization path."
		),
		"lambda_star" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only bridge-penalty estimators have a lambda regularization path."
		),
		"lambda_star_model_size" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only bridge-penalty estimators have a lambda regularization path."
		),
		"theta_hat" = list(
			classes = c("fetwfe"),
			rationale = "Only fetwfe applies the bridge fusion transform; theta_hat is the transformed coefficient vector."
		),
		"lambda_selection" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only bridge-penalty estimators have a lambda penalty to tune."
		),
		"cv_folds" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only bridge-penalty estimators have a lambda penalty to tune."
		),
		"cv_seed" = list(
			classes = c("fetwfe", "betwfe"),
			rationale = "Only bridge-penalty estimators have a lambda penalty to tune."
		),
		"fusion_structure" = list(
			classes = c("fetwfe"),
			rationale = "Only fetwfe applies the bridge fusion transform; fusion_structure selects which inverse-fusion differences matrix (cohort two-way vs. event-study) is used for the treatment-effect block."
		),
		"fusion_matrix" = list(
			classes = c("fetwfe"),
			rationale = "Only fetwfe applies the bridge fusion transform; fusion_matrix is the optional user-supplied forward differences matrix D_N that overrides fusion_structure for the treatment-effect block."
		),
		"d_inv_treat" = list(
			classes = c("fetwfe"),
			rationale = "Only fetwfe applies the bridge fusion transform; internal$d_inv_treat is solve(fusion_matrix), the inverted custom treatment-effect block consumed by eventStudy() / simultaneousCIs()."
		)
	)

	# Flatten $internal across all four classes for symmetric comparison.
	effective_slots <- list(
		fetwfe = c(
			setdiff(fetwfe:::.EXPECTED_SLOTS_FETWFE, "internal"),
			fetwfe:::.EXPECTED_INTERNAL_SLOTS_FETWFE
		),
		etwfe = c(
			setdiff(fetwfe:::.EXPECTED_SLOTS_ETWFE, "internal"),
			fetwfe:::.EXPECTED_INTERNAL_SLOTS_ETWFE
		),
		betwfe = c(
			setdiff(fetwfe:::.EXPECTED_SLOTS_BETWFE, "internal"),
			fetwfe:::.EXPECTED_INTERNAL_SLOTS_BETWFE
		),
		twfeCovs = c(
			setdiff(fetwfe:::.EXPECTED_SLOTS_TWFECOVS, "internal"),
			fetwfe:::.EXPECTED_INTERNAL_SLOTS_TWFECOVS
		)
	)
	all_classes <- names(effective_slots)
	universe <- unique(unlist(effective_slots))

	for (slot in universe) {
		observed <- all_classes[sapply(
			effective_slots,
			function(s) slot %in% s
		)]
		if (slot %in% names(DIVERGENT_SLOTS)) {
			expected <- DIVERGENT_SLOTS[[slot]]$classes
			rationale <- DIVERGENT_SLOTS[[slot]]$rationale
		} else {
			expected <- all_classes
			rationale <- "(no DIVERGENT_SLOTS entry — slot expected in all 4 classes)"
		}
		expect_true(
			setequal(observed, expected),
			info = paste0(
				"Cross-class slot parity mismatch for `",
				slot,
				"`:\n",
				"  observed in classes: ",
				paste(observed, collapse = ", "),
				"\n",
				"  expected in classes: ",
				paste(expected, collapse = ", "),
				"\n",
				"  rationale: ",
				rationale,
				"\n",
				"  Fix: either add `",
				slot,
				"` to the missing class(es)' .EXPECTED_SLOTS_<CLASS> vector, ",
				"or add/update a DIVERGENT_SLOTS entry in this test with a rationale."
			)
		)
	}
})

test_that("eventStudy() @return matches live names() across estimator classes (#84 item 4)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 0,
		density = 0.5,
		eff_size = 1,
		seed = 20260517
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 20260517
	)

	fits <- list(
		fetwfe = suppressWarnings(fetwfeWithSimulatedData(
			sim,
			q = 0.5,
			lambda_selection = "bic"
		)),
		etwfe = suppressWarnings(etwfeWithSimulatedData(sim)),
		betwfe = suppressWarnings(betwfeWithSimulatedData(
			sim,
			q = 0.5,
			lambda_selection = "bic"
		))
	)

	db <- .get_rd_db()
	expect_true(
		"eventStudy.Rd" %in% names(db),
		info = "eventStudy.Rd missing from Rd db"
	)
	doc_cols <- .extract_value_items(db[["eventStudy.Rd"]])

	for (cls in names(fits)) {
		es <- suppressWarnings(eventStudy(fits[[cls]]))
		live <- names(es)
		missing <- setdiff(live, doc_cols)
		extra <- setdiff(doc_cols, live)
		expect_true(
			length(missing) == 0,
			info = paste0(
				cls,
				": live names() not in eventStudy.Rd @return: ",
				paste(missing, collapse = ", ")
			)
		)
		expect_true(
			length(extra) == 0,
			info = paste0(
				cls,
				": eventStudy.Rd @return slots not in live names(): ",
				paste(extra, collapse = ", ")
			)
		)
	}
})

test_that("tidy.eventStudy() schema is locked across conf.int branches (#84 item 4)", {
	skip_if_not_installed("broom")
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 0,
		density = 0.5,
		eff_size = 1,
		seed = 20260517
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 20260517
	)

	fits <- list(
		fetwfe = suppressWarnings(fetwfeWithSimulatedData(
			sim,
			q = 0.5,
			lambda_selection = "bic"
		)),
		etwfe = suppressWarnings(etwfeWithSimulatedData(sim)),
		betwfe = suppressWarnings(betwfeWithSimulatedData(
			sim,
			q = 0.5,
			lambda_selection = "bic"
		))
	)

	# Hard-coded because tidy.eventStudy() @return is prose, not \describe{}.
	expected_with_ci <- c(
		"term",
		"event_time",
		"n_cohorts",
		"estimate",
		"std.error",
		"statistic",
		"p.value",
		"conf.low",
		"conf.high"
	)
	expected_no_ci <- setdiff(expected_with_ci, c("conf.low", "conf.high"))

	for (cls in names(fits)) {
		es <- suppressWarnings(eventStudy(fits[[cls]]))

		td_ci <- broom::tidy(es)
		expect_identical(
			names(td_ci),
			expected_with_ci,
			info = paste0(
				cls,
				": tidy(eventStudy()) default columns drift"
			)
		)

		td_no_ci <- broom::tidy(es, conf.int = FALSE)
		expect_identical(
			names(td_no_ci),
			expected_no_ci,
			info = paste0(
				cls,
				": tidy(eventStudy(), conf.int = FALSE) columns drift"
			)
		)
	}
})

.rd_is_internal <- function(rd) {
	any(vapply(
		rd,
		function(n) {
			identical(attr(n, "Rd_tag"), "\\keyword") &&
				identical(trimws(paste(unlist(n), collapse = "")), "internal")
		},
		logical(1)
	))
}

.rd_aliases <- function(rd) {
	al <- rd[vapply(
		rd,
		function(n) identical(attr(n, "Rd_tag"), "\\alias"),
		logical(1)
	)]
	vapply(
		al,
		function(n) trimws(paste(unlist(n), collapse = "")),
		character(1)
	)
}

test_that("no exported help page names the withheld debiasedATT() (#495)", {
	db <- .get_rd_db()
	expect_true("fetwfe.Rd" %in% names(db))
	expect_false(.rd_is_internal(db[["fetwfe.Rd"]]))
	expect_true(.rd_is_internal(db[["debiasedATT.Rd"]]))

	mentions <- names(db)[vapply(
		db,
		function(rd) {
			grepl(
				"debiasedATT",
				paste(as.character(rd), collapse = ""),
				fixed = TRUE
			)
		},
		logical(1)
	)]
	expect_true("debiasedATT.Rd" %in% mentions)
	offenders <- mentions[!vapply(db[mentions], .rd_is_internal, logical(1))]
	expect_identical(offenders, character(0), info = toString(offenders))

	expect_true("debiasedATT" %in% .rd_aliases(db[["debiasedATT.Rd"]]))
	internal_pages <- names(db)[vapply(db, .rd_is_internal, logical(1))]
	exported_internal <- intersect(
		as.character(unlist(
			lapply(db[internal_pages], .rd_aliases),
			use.names = FALSE
		)),
		getNamespaceExports("fetwfe")
	)
	expect_identical(
		exported_internal,
		character(0),
		info = toString(exported_internal)
	)
})

# Parse \dontrun{} and \donttest{} bodies too (R CMD check skips \dontrun{}).
test_that("all help-page examples parse cleanly including dontrun/donttest (#567)", {
	db <- .get_rd_db()
	expect_true("simulateDataCore.Rd" %in% names(db))

	tf <- tempfile(fileext = ".R")
	on.exit(unlink(tf), add = TRUE)

	n_with_examples <- 0L
	bad <- character(0)
	for (nm in sort(names(db))) {
		if (file.exists(tf)) {
			unlink(tf)
		}
		tools::Rd2ex(
			db[[nm]],
			out = tf,
			commentDontrun = FALSE,
			commentDonttest = FALSE
		)
		if (!file.exists(tf) || file.info(tf)$size == 0L) {
			next
		}
		n_with_examples <- n_with_examples + 1L
		err <- tryCatch(
			{
				parse(file = tf)
				NULL
			},
			error = function(e) conditionMessage(e)
		)
		if (!is.null(err)) {
			bad <- c(bad, paste0(nm, ": ", err))
		}
	}

	expect_gt(n_with_examples, 0L)
	expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
})
