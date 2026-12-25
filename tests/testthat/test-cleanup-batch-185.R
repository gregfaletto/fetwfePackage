# Regression tests: integer return types for getNumTreats()/getFirstInds()/
# getTreatInds(), and sig_eps_sq = 0 rejection in input validation.

test_that("getNumTreats / getFirstInds / getTreatInds return integer vectors (#185 SB6)", {
	nt <- fetwfe:::getNumTreats(G = 3L, T = 6L)
	expect_type(nt, "integer")
	expect_identical(nt, 12L) # 6 * 3 - 3 * 4 / 2 = 12

	fi <- fetwfe:::getFirstInds(G = 3L, T = 6L)
	expect_type(fi, "integer")
	expect_identical(fi, c(1L, 6L, 10L)) # hand-checked for G = 3, T = 6

	ti <- fetwfe:::getTreatInds(G = 3L, T = 6L, d = 2L, num_treats = nt)
	expect_type(ti, "integer")
	expect_length(ti, 12L)
})

.fm185_panel <- function() {
	set.seed(185)
	mk <- function(ids, adopt) {
		do.call(
			rbind,
			lapply(ids, function(u) {
				tr <- if (is.na(adopt)) {
					integer(4L)
				} else {
					as.integer(1:4 >= adopt)
				}
				data.frame(
					unit = as.character(u),
					year = 1:4,
					x1 = rnorm(1),
					treated = tr,
					y = rnorm(4),
					stringsAsFactors = FALSE
				)
			})
		)
	}
	rbind(mk(1:8, 3L), mk(9:16, 4L), mk(17:24, NA))
}

test_that("input validator rejects sig_eps_sq = 0 with a positive-only message (#185 SB2)", {
	pd <- .fm185_panel()
	v0 <- fetwfe:::.collect_etwfe_input_violations(
		pdata = pd,
		time_var = "year",
		unit_var = "unit",
		treatment = "treated",
		response = "y",
		covs = "x1",
		sig_eps_sq = 0
	)
	expect_true(any(grepl("sig_eps_sq must be positive", v0)))

	v1 <- fetwfe:::.collect_etwfe_input_violations(
		pdata = pd,
		time_var = "year",
		unit_var = "unit",
		treatment = "treated",
		response = "y",
		covs = "x1",
		sig_eps_sq = 1
	)
	expect_false(any(grepl("sig_eps_sq", v1)))
})

test_that("input validator rejects infinite variance components (#492)", {
	pd <- .fm185_panel()
	for (arg in c("sig_eps_sq", "sig_eps_c_sq")) {
		args <- list(
			pdata = pd,
			time_var = "year",
			unit_var = "unit",
			treatment = "treated",
			response = "y",
			covs = "x1"
		)
		args[[arg]] <- Inf
		v <- do.call(fetwfe:::.collect_etwfe_input_violations, args)
		expect_true(any(grepl(paste(arg, "must be finite"), v)))
	}
})
