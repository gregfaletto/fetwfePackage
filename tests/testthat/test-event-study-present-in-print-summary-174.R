library(testthat)
library(fetwfe)

# Event-study rendering in print()/summary() on consecutive and scattered
# cohorts, plus getFirstIndsFromOffsets() vs. getFirstInds() parity.

# print() uses "Event-Study..."; summary() uses "Event Study...".
.es_header_pattern <- "Event[ -]Study"

test_that("print(res) and summary(res) render an Event Study section on consecutive-cohort synthetic fits", {
	set.seed(2026)
	coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
	# seed = NA uses the ambient RNG without the seed = NULL warning.
	sim <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	for (res in list(
		fetwfeWithSimulatedData(sim, q = 0.5),
		etwfeWithSimulatedData(sim),
		betwfeWithSimulatedData(sim, q = 0.5)
	)) {
		out_print <- paste(capture.output(print(res)), collapse = "\n")
		expect_match(out_print, .es_header_pattern)

		out_summary <- paste(
			capture.output(print(summary(res))),
			collapse = "\n"
		)
		expect_match(out_summary, .es_header_pattern)
	}
})

test_that("print(res) and summary(res) render an Event Study section on divorce (scattered cohorts)", {
	skip_on_cran()
	skip_if_not_installed("bacondecomp")
	data(divorce, package = "bacondecomp")
	res <- suppressWarnings(fetwfe(
		pdata = divorce[divorce$sex == 2, ],
		time_var = "year",
		unit_var = "st",
		treatment = "changed",
		covs = c("murderrate", "lnpersinc", "afdcrolls"),
		response = "suiciderate_elast_jag",
		sig_eps_sq = 0.0344,
		sig_eps_c_sq = 0.1507,
		add_ridge = TRUE,
		verbose = FALSE
	))
	expect_identical(as.integer(res$R), 12L)
	expect_identical(as.integer(res$T), 33L)
	offsets <- fetwfe:::.derive_cohort_offsets_from_fit(res)
	expect_false(identical(offsets, seq.int(2L, res$R + 1L)))
	expect_identical(
		as.integer(offsets),
		c(6L, 7L, 8L, 9L, 10L, 11L, 12L, 13L, 14L, 17L, 21L, 22L)
	)

	es <- eventStudy(res)
	expect_s3_class(es, "eventStudy")
	expect_true(nrow(es) > 0L)

	out_print <- paste(capture.output(print(res)), collapse = "\n")
	expect_match(out_print, .es_header_pattern)
	out_summary <- paste(
		capture.output(print(summary(res))),
		collapse = "\n"
	)
	expect_match(out_summary, .es_header_pattern)
})

# Synthetic scattered-cohort panel (offsets 3, 5, 6 in T = 7) so this path is
# covered even when bacondecomp is not installed.
test_that("print(res) and summary(res) render an Event Study section on a synthetic scattered-cohort fit", {
	set.seed(174)
	T_panel <- 7L
	make_cohort <- function(ids, adopt) {
		do.call(
			rbind,
			lapply(ids, function(uid) {
				x1 <- rnorm(1)
				unit_fe <- rnorm(1, sd = 0.5)
				treated <- if (is.na(adopt)) {
					integer(T_panel)
				} else {
					as.integer(seq_len(T_panel) >= adopt)
				}
				y <- unit_fe +
					0.1 * seq_len(T_panel) +
					0.6 * x1 +
					1.5 * treated +
					rnorm(T_panel, sd = 0.3)
				data.frame(
					unit = as.character(uid),
					year = seq_len(T_panel),
					x1 = x1,
					treated = treated,
					y = y,
					stringsAsFactors = FALSE
				)
			})
		)
	}
	pdata <- rbind(
		make_cohort(1:30, 3L), # cohort offset 3
		make_cohort(31:60, 5L), # cohort offset 5
		make_cohort(61:90, 6L), # cohort offset 6
		make_cohort(91:120, NA) # never-treated
	)

	res <- suppressWarnings(fetwfe(
		pdata = pdata,
		time_var = "year",
		unit_var = "unit",
		treatment = "treated",
		response = "y",
		covs = "x1",
		sig_eps_sq = 0.09,
		sig_eps_c_sq = 0.25,
		add_ridge = TRUE,
		verbose = FALSE
	))

	expect_identical(as.integer(res$R), 3L)
	expect_identical(as.integer(res$T), 7L)
	offsets <- fetwfe:::.derive_cohort_offsets_from_fit(res)
	expect_false(
		identical(as.integer(offsets), seq.int(2L, as.integer(res$R) + 1L))
	)
	expect_identical(as.integer(offsets), c(3L, 5L, 6L))

	es <- eventStudy(res)
	expect_s3_class(es, "eventStudy")
	expect_true(nrow(es) > 0L)

	out_print <- paste(capture.output(print(res)), collapse = "\n")
	expect_match(out_print, .es_header_pattern)
	out_summary <- paste(
		capture.output(print(summary(res))),
		collapse = "\n"
	)
	expect_match(out_summary, .es_header_pattern)
})

test_that("getFirstIndsFromOffsets reduces to getFirstInds on consecutive offsets", {
	cases <- list(
		c(R = 1, T = 3),
		c(R = 2, T = 4),
		c(R = 2, T = 5),
		c(R = 3, T = 5),
		c(R = 3, T = 6),
		c(R = 5, T = 7),
		c(R = 10, T = 20),
		c(R = 12, T = 33) # divorce-scale, with consecutive offsets
	)
	for (rc in cases) {
		R_v <- as.integer(rc[["R"]])
		T_v <- as.integer(rc[["T"]])
		old <- fetwfe:::getFirstInds(G = R_v, T = T_v)
		new <- fetwfe:::getFirstIndsFromOffsets(
			cohort_offsets_int = seq.int(2L, R_v + 1L),
			T = T_v
		)
		expect_identical(
			as.integer(new),
			as.integer(old),
			info = paste0("R = ", R_v, ", T = ", T_v)
		)
	}
})

test_that("getFirstIndsFromOffsets matches a hand-verified scattered-cohort layout", {
	got <- fetwfe:::getFirstIndsFromOffsets(
		cohort_offsets_int = c(2L, 4L, 5L),
		T = 6L
	)
	expect_identical(as.integer(got), c(1L, 6L, 9L))

	divorce_offsets <- c(6L, 7L, 8L, 9L, 10L, 11L, 12L, 13L, 14L, 17L, 21L, 22L)
	got_div <- fetwfe:::getFirstIndsFromOffsets(
		cohort_offsets_int = divorce_offsets,
		T = 33L
	)
	expect_identical(
		as.integer(got_div),
		c(1L, 29L, 56L, 82L, 107L, 131L, 154L, 176L, 197L, 217L, 234L, 247L)
	)
	last_first <- got_div[length(got_div)]
	last_count <- 33L - divorce_offsets[length(divorce_offsets)] + 1L
	expect_identical(
		as.integer(last_first + last_count - 1L),
		258L
	)
})
