# Degenerate-band silence policy and $ci schema in the high-dim (p >= N*T) arm.
# .fit_band_for_family() passes warn_degenerate_highdim = FALSE so fetwfe() and
# betwfe() stay silent when all treatment effects zero out, while direct
# simultaneousCIs() warns. Keep the top invariants block so fixture drift fails
# loudly rather than making downstream silence/schema checks vacuous.

.dbp429_cf <- genCoefs(
	G = 4,
	T = 6,
	d = 12,
	density = 0.5,
	eff_size = 2,
	seed = 422
)
.dbp429_sim <- simulateData(
	.dbp429_cf,
	N = 30,
	sig_eps_sq = 1,
	sig_eps_c_sq = 0.5,
	seed = 422
)

# No suppressWarnings(): these calls must remain warning-free.
.dbp429_fits <- list(
	fetwfe = fetwfeWithSimulatedData(
		.dbp429_sim,
		q = 0.5,
		lambda_selection = "bic"
	),
	betwfe = betwfeWithSimulatedData(
		.dbp429_sim,
		q = 0.5,
		lambda_selection = "bic"
	)
)

.dbp429_ci_names <- c(
	"effect",
	"estimate",
	"simultaneous_ci_low",
	"simultaneous_ci_high",
	"pointwise_ci_low",
	"pointwise_ci_high"
)

test_that("the degenerate high-dim fixture really is degenerate and high-dim (#429 items 6-7)", {
	for (nm in names(.dbp429_fits)) {
		fit <- .dbp429_fits[[nm]]
		expect_true(fit$p >= fit$N * fit$T, info = nm)
		expect_true(all(fit$catt_hats == 0), info = nm)
		# Silence checks below require calc_ses = TRUE and ci_type = "simultaneous".
		expect_true(fit$calc_ses, info = nm)
		expect_identical(fit$ci_type, "simultaneous", info = nm)
	}
})

test_that("the #304 policy keeps the fit silent while simultaneousCIs() warns (#429 item 6)", {
	# Re-run fits inside expect_no_warning() to assert fit-time silence directly.
	expect_no_warning(fetwfeWithSimulatedData(
		.dbp429_sim,
		q = 0.5,
		lambda_selection = "bic"
	))
	expect_no_warning(betwfeWithSimulatedData(
		.dbp429_sim,
		q = 0.5,
		lambda_selection = "bic"
	))

	for (nm in names(.dbp429_fits)) {
		fit <- .dbp429_fits[[nm]]

		for (fam in c("cohort", "event_study")) {
			# "bridge selection is NOT " distinguishes the high-dim warning arm
			# from the shared prefix of the message() arm.
			expect_warning(
				simultaneousCIs(fit, family = fam),
				"bridge selection is NOT ",
				fixed = TRUE,
				info = paste(nm, fam)
			)
		}

		# Call .fit_band_for_family() directly: eventStudy() sets calc_ses = FALSE
		# on an all-zeroed bridge, and fits only call it for cohort. Caution (#475):
		# it hardcodes has_valid_ses = TRUE, so calc_ses = FALSE inputs are invalid.
		expected_rows <- c(
			cohort = nrow(fit$catt_df),
			event_study = fit$T - 1L
		)
		for (fam in c("cohort", "event_study")) {
			expect_no_warning(
				fetwfe:::.fit_band_for_family(
					fit,
					fam,
					0.05,
					expected_rows[[fam]]
				)
			)
			# Non-vacuity: .fit_band_for_family() returns NULL on error/row mismatch.
			expect_false(
				is.null(fetwfe:::.fit_band_for_family(
					fit,
					fam,
					0.05,
					expected_rows[[fam]]
				)),
				info = paste(nm, fam)
			)
		}
	}
})

# Relies on the top invariants block to guarantee the degenerate high-dim path.
test_that("the degenerate band's $ci carries exactly six columns in order (#429 item 7)", {
	for (nm in names(.dbp429_fits)) {
		for (fam in c("cohort", "event_study")) {
			sci <- suppressWarnings(simultaneousCIs(
				.dbp429_fits[[nm]],
				family = fam
			))
			expect_identical(
				names(sci$ci),
				.dbp429_ci_names,
				info = paste(nm, fam)
			)
		}
	}
})
