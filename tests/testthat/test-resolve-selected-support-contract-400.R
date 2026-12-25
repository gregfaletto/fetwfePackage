library(testthat)
library(fetwfe)

# Direct contract tests for .resolve_selected_support() across all four
# estimator classes, including single-selection (drop = FALSE) and empty support.

.resolve <- get(".resolve_selected_support", envir = asNamespace("fetwfe"))
.getFirstInds <- get("getFirstInds", envir = asNamespace("fetwfe"))

.args_for <- function(fit, beta_hat = fit$beta_hat) {
	treat_inds <- fit$treat_inds
	list(
		x = fit,
		treat_inds = treat_inds,
		num_treats = length(treat_inds),
		first_inds = .getFirstInds(G = fit$G, T = fit$T),
		G = fit$G,
		beta_hat = beta_hat,
		tes = beta_hat[treat_inds]
	)
}

.make_fits <- function() {
	cf <- genCoefs(G = 4, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 270)
	sim <- simulateData(
		cf,
		N = 160,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 270
	)
	base <- list(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		verbose = FALSE
	)
	list(
		fetwfe = do.call(fetwfe, c(base, list(lambda_selection = "bic"))),
		betwfe = do.call(betwfe, c(base, list(lambda_selection = "bic"))),
		etwfe = do.call(etwfe, base),
		twfeCovs = do.call(twfeCovs, base)
	)
}

fits <- .make_fits()

test_that("etwfe/twfeCovs use the NA all-features sentinel + full diag (#400)", {
	for (cls in c("etwfe", "twfeCovs")) {
		r <- do.call(.resolve, .args_for(fits[[cls]]))
		nt <- length(fits[[cls]]$treat_inds)
		expect_identical(r$sel_feat_inds, NA) # scalar NA sentinel
		expect_identical(r$sel_treat_inds_shifted, seq_len(nt))
		expect_true(is.matrix(r$d_inv_treat_sel))
		expect_identical(dim(r$d_inv_treat_sel), c(nt, nt))
		expect_equal(r$d_inv_treat_sel, diag(nt))
	}
})

test_that("fetwfe/betwfe d_inv_treat_sel keeps drop=FALSE on ordinary fits (#400)", {
	for (cls in c("fetwfe", "betwfe")) {
		r <- do.call(.resolve, .args_for(fits[[cls]]))
		k <- length(r$sel_treat_inds_shifted)
		expect_gte(k, 1L) # the fit selected something
		expect_true(is.matrix(r$d_inv_treat_sel))
		expect_identical(ncol(r$d_inv_treat_sel), k)
		expect_false(is.na(r$sel_feat_inds[1])) # NOT the sentinel for these classes
	}
})

test_that("betwfe d_inv_treat_sel stays a 1-col matrix with a single selection (#400 drop=FALSE)", {
	a <- .args_for(fits$betwfe)
	a$beta_hat[a$treat_inds] <- 0
	a$beta_hat[a$treat_inds[1]] <- 1 # exactly one selected treatment cell
	a$tes <- a$beta_hat[a$treat_inds]
	r <- do.call(.resolve, a)
	expect_length(r$sel_treat_inds_shifted, 1L)
	expect_true(is.matrix(r$d_inv_treat_sel)) # drop=FALSE: NOT dropped to a vector
	expect_identical(ncol(r$d_inv_treat_sel), 1L)
})

test_that("fetwfe d_inv_treat_sel stays a 1-col matrix with a single selection (#429 item 8)", {
	# fetwfe reads x$internal$theta_hat (offset +1L for intercept), not beta_hat.
	# Caution: mutating theta_hat leaves f off-contract, and .validate_fetwfe()
	# does not check theta_hat, so do not pass f to public accessors.
	f <- fits$fetwfe
	num_treats <- length(f$treat_inds)
	f$internal$theta_hat[1L + f$treat_inds] <- 0
	f$internal$theta_hat[1L + f$treat_inds[1]] <- 1 # exactly one selected cell
	r <- do.call(.resolve, .args_for(f))

	expect_length(r$sel_treat_inds_shifted, 1L)
	expect_true(is.matrix(r$d_inv_treat_sel))
	expect_identical(dim(r$d_inv_treat_sel), c(as.integer(num_treats), 1L))

	# Confirm fused fetwfe branch ran (differs from betwfe's diagonal column).
	expect_false(identical(r$d_inv_treat_sel[, 1], diag(num_treats)[, 1]))
})

test_that("fetwfe/betwfe d_inv_treat_sel is NULL on empty selection (#400)", {
	a <- .args_for(fits$betwfe)
	a$beta_hat[a$treat_inds] <- 0
	a$tes <- a$beta_hat[a$treat_inds]
	rb <- do.call(.resolve, a)
	expect_length(rb$sel_treat_inds_shifted, 0L)
	expect_null(rb$d_inv_treat_sel)
	f <- fits$fetwfe
	f$internal$theta_hat[1L + f$treat_inds] <- 0
	rf <- do.call(.resolve, .args_for(f))
	expect_length(rf$sel_treat_inds_shifted, 0L)
	expect_null(rf$d_inv_treat_sel)
})
