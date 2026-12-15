# Issue #429 item 3 & #614 item C2: all four class validators route C6/C8
# through the shared `.check_c6_dims()` helper reading `$internal`.
#
# Each cell applies a single mutation to a fresh copy of a live fit (one
# mutation per copy because `.assert_contract()` stops on the first violation),
# mutating only `$internal` for `y`, `X_ints`, and `calc_ses` while leaving
# top-level mirrors untouched so C6/C8 are checked on `$internal` before C11.
#
# Every `expect_error()` anchor passes `fixed = TRUE` because the contract
# names contain parentheses, `$`, and `*` (`C6 nrow(internal$X_ints) == N * T`).

# ------------------------------------------------------------------------------
# Shared fixture: one simulated panel, four live fits (matching the fixture
# recipe in tests/testthat/test-class-validators.R).
# ------------------------------------------------------------------------------
.c6r429_sim <- simulateData(
	genCoefs(G = 2, T = 3, d = 2, density = 0.5, eff_size = 1, seed = 17052026),
	N = 80,
	sig_eps_sq = 1,
	sig_eps_c_sq = 0.5,
	seed = 17052026
)

.c6r429_fits <- list(
	fetwfe = suppressWarnings(fetwfeWithSimulatedData(.c6r429_sim, q = 0.5)),
	etwfe = suppressWarnings(etwfeWithSimulatedData(.c6r429_sim)),
	betwfe = suppressWarnings(betwfeWithSimulatedData(.c6r429_sim, q = 0.5)),
	twfeCovs = suppressWarnings(twfeCovsWithSimulatedData(.c6r429_sim))
)

.c6r429_validators <- list(
	fetwfe = fetwfe:::.validate_fetwfe,
	etwfe = fetwfe:::.validate_etwfe,
	betwfe = fetwfe:::.validate_betwfe,
	twfeCovs = fetwfe:::.validate_twfeCovs
)

test_that("all four class validators route C6/C8 through .check_c6_dims() on $internal (#429 item 3, #614)", {
	for (cls in names(.c6r429_fits)) {
		fit <- .c6r429_fits[[cls]]
		validate <- .c6r429_validators[[cls]]

		# Baseline: well-formed live fit passes silently.
		expect_silent(validate(fit))

		# --- C6, three dimension contracts -----------------------------------
		cells <- list(
			beta_hat = list(
				mutate = function(o) {
					o$beta_hat <- o$beta_hat[-1]
					o
				},
				contract = "C6 length(beta_hat) == p"
			),
			y = list(
				mutate = function(o) {
					o$internal$y <- o$internal$y[-1]
					o
				},
				contract = "C6 length(internal$y) == N * T"
			),
			X_ints = list(
				mutate = function(o) {
					o$internal$X_ints <- o$internal$X_ints[-1, , drop = FALSE]
					o
				},
				contract = "C6 nrow(internal$X_ints) == N * T"
			)
		)

		for (cell in names(cells)) {
			expect_error(
				validate(cells[[cell]]$mutate(fit)),
				paste0(
					".validate_",
					cls,
					"(): contract violation `",
					cells[[cell]]$contract,
					"`"
				),
				fixed = TRUE,
				info = paste(cls, cell)
			)
		}

		# --- C8, calc_ses ----------------------------------------------------
		# `isTRUE(calc_ses)` is FALSE for any non-logical value, which sends
		# `.check_se_consistency()` (C1, run earlier) into its SE-must-be-NA
		# branch. NA-ing the SE-bearing slots first lets the mutation reach C8.
		na_only <- fit
		na_only$att_se <- NA_real_
		na_only$catt_ses <- rep(NA_real_, length(na_only$catt_ses))
		na_only$att_p_value <- NA_real_

		# Control: the NA-ed copy alone is valid.
		expect_silent(validate(na_only))

		mutated <- na_only
		mutated$internal$calc_ses <- "TRUE"
		expect_error(
			validate(mutated),
			paste0(
				".validate_",
				cls,
				"(): contract violation `C8 calc_ses is length-1 logical`"
			),
			fixed = TRUE,
			info = paste(cls, "calc_ses")
		)
	}
})
