# Singular-Gram policy across public accessors: eventStudy() and cohortTimeATTs()
# degrade to all-NA SEs, while simultaneousCIs() stops. Induced by making two
# selected columns of X_final identical after fitting (cohortStudy() reads stored
# fit-time SEs and does not recompute the Gram).

.cs429_dat <- local({
	cf <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 429)
	simulateData(cf, N = 80, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 429)
})

# q = 0.5 is needed so unmodified fetwfe fits can compute SEs (q >= 1 sets NA).
.cs429_cases <- list(
	list(
		label = "fetwfe/default",
		fit = function() {
			fetwfeWithSimulatedData(
				.cs429_dat,
				q = 0.5,
				se_type = "default",
				lambda_selection = "bic",
				verbose = FALSE
			)
		}
	),
	list(
		label = "fetwfe/cluster",
		fit = function() {
			fetwfeWithSimulatedData(
				.cs429_dat,
				q = 0.5,
				se_type = "cluster",
				lambda_selection = "bic",
				verbose = FALSE
			)
		}
	),
	# etwfe performs no selection (all-features sentinel branch).
	list(
		label = "etwfe",
		fit = function() etwfeWithSimulatedData(.cs429_dat, verbose = FALSE)
	)
)

.cs429_calc_ses <- function(x) {
	x$internal$calc_ses
}
.cs429_get_X <- function(x) {
	x$internal$X_final
}
.cs429_set_X <- function(x, M) {
	x$internal$X_final <- M
	if (!inherits(x, "fetwfe")) {
		x$X_final <- M
	}
	x
}
# Selected support for fetwfe vs. all columns for etwfe.
.cs429_sel <- function(x) {
	if (inherits(x, "fetwfe")) {
		which(x$internal$theta_hat[2:(x$p + 1)] != 0)
	} else {
		seq_len(ncol(x$internal$X_final))
	}
}

for (.cs429_case in .cs429_cases) {
	test_that(
		paste0(
			"PRECOND ",
			.cs429_case$label,
			": the unmodified fit reports real SEs (#429)"
		),
		{
			fit <- .cs429_case$fit()
			expect_true(isTRUE(.cs429_calc_ses(fit)))
			expect_true(any(is.finite(eventStudy(fit)$se)))
		}
	)

	test_that(
		paste0(
			"POLICY ",
			.cs429_case$label,
			": a singular selected-support Gram degrades at eventStudy()/cohortTimeATTs() and stops at simultaneousCIs() (#429)"
		),
		{
			fit <- .cs429_case$fit()
			sel <- .cs429_sel(fit)
			X_mod <- .cs429_get_X(fit)
			X_mod[, sel[2]] <- X_mod[, sel[1]]
			fit_mod <- .cs429_set_X(fit, X_mod)

			# Modified fit stays valid (validators do not check X_final rank).
			expect_no_error(fetwfe:::.assert_estimator_object(fit_mod))

			expect_warning(es_se <- eventStudy(fit_mod)$se, "not invertible")
			expect_true(length(es_se) > 0 && all(is.na(es_se)))
			expect_warning(
				cta_se <- cohortTimeATTs(fit_mod)$se,
				"not invertible"
			)
			expect_true(length(cta_se) > 0 && all(is.na(cta_se)))

			# Nest tryCatch() inside expect_warning() so the warning is observed and
			# the caught error is reused by the message assertions below.
			expect_warning(
				e <- tryCatch(
					simultaneousCIs(fit_mod, family = "cohort"),
					error = function(e) e
				),
				"not invertible"
			)
			expect_s3_class(e, "error")
			emsg <- if (inherits(e, "condition")) {
				conditionMessage(e)
			} else {
				NA_character_
			}
			# The high-dimensional remedy depends on the estimator (#538).
			is_fetwfe <- inherits(fit_mod, "fetwfe")
			remedy <- fetwfe:::.highdim_band_remedy(is_fetwfe)
			expect_identical(
				emsg,
				paste0(
					fetwfe:::.SINGULAR_GRAM_ANALYTIC_STOP_MSG,
					" For a high-dimensional (p >= NT) design: ",
					remedy
				)
			)
			expect_true(grepl("not invertible", emsg, fixed = TRUE))
			expect_identical(
				grepl("bootstrap", emsg, fixed = TRUE),
				is_fetwfe
			)
		}
	)
}
