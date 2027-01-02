# Standard errors and confidence bands must not depend on the units of the
# covariates. Dividing a covariate by a constant multiplies its coefficients by
# that constant and leaves every treatment effect unchanged.

units_panel_713 <- function() {
	set.seed(713)
	N <- 60L
	T <- 4L
	cohort <- rep(c(0L, 0L, 2L, 3L), length.out = N)
	x <- rnorm(N)
	z <- rnorm(N)
	d <- expand.grid(time = seq_len(T), i = seq_len(N))
	d$unit <- sprintf("u%02d", d$i)
	d$treated <- as.integer(cohort[d$i] > 0L & d$time >= cohort[d$i])
	d$x <- x[d$i]
	d$z <- z[d$i]
	d$y <- (1 + d$x) * d$treated + 0.5 * d$x + rnorm(N)[d$i] + rnorm(nrow(d))
	d[c("unit", "time", "treated", "x", "z", "y")]
}

# Fits with the covariate `x` multiplied by `units`. The seed fixes the
# cross-validation folds of `fetwfe()` and `betwfe()`.
fit_units_713 <- function(estimator, units, se_type) {
	pdata <- units_panel_713()
	pdata$x <- units * pdata$x
	set.seed(713)
	estimator(
		pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treated",
		response = "y",
		covs = c("x", "z"),
		sig_eps_sq = 1,
		sig_eps_c_sq = 1,
		se_type = se_type
	)
}

test_that("standard errors do not depend on the units of a covariate (#713)", {
	estimators <- list(
		fetwfe = fetwfe,
		etwfe = etwfe,
		betwfe = betwfe,
		twfeCovs = twfeCovs
	)
	for (name in names(estimators)) {
		for (se_type in c("default", "cluster")) {
			ses <- function(units) {
				fit <- fit_units_713(estimators[[name]], units, se_type)
				c(
					fit$att_se,
					fit$catt_df$se,
					if (name != "twfeCovs") {
						c(eventStudy(fit)$se, cohortTimeATTs(fit)$se)
					}
				)
			}
			reference <- ses(1)
			expect_length(reference, if (name == "twfeCovs") 3L else 11L)
			expect_true(all(is.finite(reference)))
			for (units in c(1e-9, 1e12)) {
				expect_no_warning(rescaled <- ses(units))
				expect_equal(
					rescaled,
					reference,
					tolerance = 1e-6,
					label = paste0(name, "(", se_type, ") at ", units)
				)
			}
		}
	}
})

test_that("simultaneous bands do not depend on the units of a covariate (#713)", {
	for (estimator in list(fetwfe, etwfe)) {
		for (method in c("analytic", "bootstrap")) {
			band <- function(units) {
				fit <- fit_units_713(estimator, units, "default")
				ci <- simultaneousCIs(fit, method = method, seed = 713)$ci
				c(ci$simultaneous_ci_low, ci$simultaneous_ci_high)
			}
			reference <- band(1)
			expect_length(reference, 6L)
			expect_true(all(is.finite(reference)))
			for (units in c(1e-9, 1e12)) {
				expect_no_warning(rescaled <- band(units))
				expect_equal(rescaled, reference, tolerance = 1e-4)
			}
		}
	}
})

test_that("variances do not depend on the level of a covariate (#713)", {
	N <- 40L
	T <- 3L
	set.seed(713)
	X <- matrix(rnorm(N * T * 4L), N * T, 4L)
	# Close enough to the first column that getGramInv() also checks the rank.
	X[, 4L] <- X[, 1L] + 1e-5 * X[, 4L]
	y <- drop(X %*% c(1, 2, 0, 0)) + rnorm(N * T)

	# The variance of the third coefficient, from the inverse Gram matrix, the
	# sandwich, and the bootstrap scores. It depends on the other columns only
	# through the space that they span together with the intercept.
	variances <- function(X) {
		gram_inv <- getGramInv(N, T, X, 3L, 1L, calc_ses = TRUE)$gram_inv
		sandwich <- .assemble_cluster_robust_sandwich(
			X,
			y,
			N,
			T,
			treat_inds = 1L
		)$sandwich_full
		scores <- .build_regression_if(X, y, N, T, diag(4L))
		list(
			gram_inv = gram_inv[1L],
			sandwich = sandwich[3L, 3L],
			scores = sum(scores[, 3L]^2)
		)
	}
	shifted <- X
	shifted[, 2L] <- 1e9 + X[, 2L]

	reference <- variances(X)
	expect_true(all(is.finite(unlist(reference))))
	expect_equal(variances(shifted), reference, tolerance = 1e-5)
})
