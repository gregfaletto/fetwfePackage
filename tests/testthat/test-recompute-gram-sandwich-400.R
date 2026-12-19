# Synthetic unit tests for .recompute_gram_and_sandwich(): on_singular policy
# ("degrade" vs "stop"), default formal order, and call. = FALSE on stop.

test_that(".recompute_gram_and_sandwich() degrades vs stops on a singular selected-support Gram (#400)", {
	# Identical columns 1 and 2 make the selected-support centered Gram singular.
	N <- 4L
	T <- 2L
	n <- N * T
	x1 <- as.double(seq_len(n))
	X_sing <- cbind(x1, x1, rep(c(1, 0), n / 2))
	y_final <- rep(0, n)
	treat_inds <- c(1L, 2L)
	num_treats <- 2L
	sel_feat_inds <- c(1L, 2L, 3L)
	sel_treat_inds_shifted <- c(1L, 2L)

	gs <- suppressWarnings(fetwfe:::.recompute_gram_and_sandwich(
		X_final = X_sing,
		y_final = y_final,
		N = N,
		T = T,
		treat_inds = treat_inds,
		num_treats = num_treats,
		sel_feat_inds = sel_feat_inds,
		sel_treat_inds_shifted = sel_treat_inds_shifted,
		se_type = "cluster",
		on_singular = "degrade"
	))
	expect_false(isTRUE(gs$calc_ses))
	expect_null(gs$sandwich_full)
	expect_null(gs$treat_block_mask)

	msg <- fetwfe:::.SINGULAR_GRAM_ANALYTIC_STOP_MSG
	err <- tryCatch(
		suppressWarnings(fetwfe:::.recompute_gram_and_sandwich(
			X_final = X_sing,
			y_final = y_final,
			N = N,
			T = T,
			treat_inds = treat_inds,
			num_treats = num_treats,
			sel_feat_inds = sel_feat_inds,
			sel_treat_inds_shifted = sel_treat_inds_shifted,
			se_type = "default",
			on_singular = "stop",
			stop_message = msg
		)),
		error = function(e) conditionMessage(e)
	)
	expect_identical(err, msg)

	X_ok <- cbind(x1, x1^2, rep(c(1, 0), n / 2))
	gs_ok <- fetwfe:::.recompute_gram_and_sandwich(
		X_final = X_ok,
		y_final = as.double(seq_len(n)),
		N = N,
		T = T,
		treat_inds = treat_inds,
		num_treats = num_treats,
		sel_feat_inds = sel_feat_inds,
		sel_treat_inds_shifted = sel_treat_inds_shifted,
		se_type = "cluster",
		on_singular = "stop",
		stop_message = msg
	)
	expect_true(isTRUE(gs_ok$calc_ses))
	expect_true(is.matrix(gs_ok$gram_inv))
	expect_false(is.null(gs_ok$sandwich_full))
	expect_length(gs_ok$treat_block_mask, length(sel_feat_inds))
})

# Fixture rebuilt locally so T <- 2L does not shadow base::T at file scope.
test_that(".recompute_gram_and_sandwich() defaults to degrade and errors without a call (#429)", {
	N <- 4L
	T <- 2L
	n <- N * T
	x1 <- as.double(seq_len(n))
	X_sing <- cbind(x1, x1, rep(c(1, 0), n / 2))
	shared <- list(
		X_final = X_sing,
		y_final = rep(0, n),
		N = N,
		T = T,
		treat_inds = c(1L, 2L),
		num_treats = 2L,
		sel_feat_inds = c(1L, 2L, 3L),
		sel_treat_inds_shifted = c(1L, 2L),
		se_type = "default"
	)

	expect_identical(
		eval(formals(fetwfe:::.recompute_gram_and_sandwich)$on_singular),
		c("degrade", "stop")
	)
	gs_default <- suppressWarnings(do.call(
		fetwfe:::.recompute_gram_and_sandwich,
		shared
	))
	expect_false(isTRUE(gs_default$calc_ses))

	e <- tryCatch(
		suppressWarnings(do.call(
			fetwfe:::.recompute_gram_and_sandwich,
			c(
				shared,
				list(
					on_singular = "stop",
					stop_message = fetwfe:::.SINGULAR_GRAM_ANALYTIC_STOP_MSG
				)
			)
		)),
		error = function(e) e
	)
	expect_s3_class(e, "error")
	expect_null(conditionCall(e))
	expect_identical(
		conditionMessage(e),
		fetwfe:::.SINGULAR_GRAM_ANALYTIC_STOP_MSG
	)
})
