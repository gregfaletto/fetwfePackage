# Retry-machinery error handling and hoisted validation (#466, #467).

test_that(".retry_until_rank_ok() exhaustion formats dimensions and omits internal call (#466, #467)", {
	assignment_coefs <- fetwfe:::.gen_assignment_coefs(
		G = 3L,
		d = 1L,
		type = "multinomial",
		strength = 1.0,
		seed = 1L
	)
	set.seed(4661L)
	e <- tryCatch(
		fetwfe:::.retry_until_rank_ok(
			N = 4L,
			d = 1L,
			T = 5L,
			G = 3L,
			distribution = "gaussian",
			guarantee_rank_condition = TRUE,
			assignment_coefs = assignment_coefs,
			max_iters = 2L,
			label = ""
		),
		error = function(e) e
	)
	expect_s3_class(e, "error")
	expect_null(call_of(e))
	expect_match(
		msg_of(e),
		"Failed to draw cohort assignments satisfying the rank condition (min count >= d + 1) after 2 attempts",
		fixed = TRUE
	)
	expect_match(msg_of(e), "N = 4, G = 3, d = 1.", fixed = TRUE)
})

test_that(".retry_until_rank_ok() formats non-integral N, G, and d without warning (#466)", {
	assignment_coefs <- fetwfe:::.gen_assignment_coefs(
		G = 3L,
		d = 1L,
		type = "multinomial",
		strength = 1.0,
		seed = 1L
	)

	set.seed(4662L)
	e_ng <- expect_no_warning(
		tryCatch(
			fetwfe:::.retry_until_rank_ok(
				N = 4.5,
				d = 1L,
				T = 5L,
				G = 3.5,
				distribution = "gaussian",
				guarantee_rank_condition = TRUE,
				assignment_coefs = assignment_coefs,
				max_iters = 2L,
				label = ""
			),
			error = function(e) e
		)
	)
	expect_s3_class(e_ng, "error")
	expect_null(call_of(e_ng))
	expect_match(msg_of(e_ng), "N = 4.5, G = 3.5, d = 1.", fixed = TRUE)

	set.seed(4663L)
	e_d <- expect_no_warning(
		tryCatch(
			fetwfe:::.retry_until_rank_ok(
				N = 1L,
				d = 1.5,
				T = 5L,
				G = 3L,
				distribution = "gaussian",
				guarantee_rank_condition = TRUE,
				assignment_coefs = assignment_coefs,
				max_iters = 2L,
				label = ""
			),
			error = function(e) e
		)
	)
	expect_s3_class(e_d, "error")
	expect_null(call_of(e_d))
	expect_match(msg_of(e_d), "N = 1, G = 3, d = 1.5.", fixed = TRUE)
})

test_that("simulateData() rejects non-integral N at entry and reports integral N exhaustion without call prefix (#466, #467, #672)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 1,
		density = 0.5,
		eff_size = 1,
		assignment_type = "multinomial",
		assignment_strength = 50,
		seed = 1L
	)
	e_frac <- expect_no_warning(
		tryCatch(
			simulateData(
				coefs,
				N = 8.5,
				sig_eps_sq = 0.5,
				sig_eps_c_sq = 0.5,
				guarantee_rank_condition = TRUE,
				seed = 1L
			),
			error = function(e) e
		)
	)
	expect_s3_class(e_frac, "error")
	expect_null(call_of(e_frac))
	expect_match(
		msg_of(e_frac),
		"N must be a positive integer value",
		fixed = TRUE
	)

	e <- expect_no_warning(
		tryCatch(
			simulateData(
				coefs,
				N = 8L,
				sig_eps_sq = 0.5,
				sig_eps_c_sq = 0.5,
				guarantee_rank_condition = TRUE,
				seed = 1L
			),
			error = function(e) e
		)
	)
	expect_s3_class(e, "error")
	expect_null(call_of(e))
	expect_match(msg_of(e), "N = 8, G = 3, d = 1.", fixed = TRUE)
})

test_that(".retry_until_rank_ok() formats non-rank-condition auxiliary label exhaustion (#467)", {
	assignment_coefs <- fetwfe:::.gen_assignment_coefs(
		G = 3L,
		d = 1L,
		type = "multinomial",
		strength = 1.0,
		seed = 1L
	)
	set.seed(4664L)
	e <- tryCatch(
		fetwfe:::.retry_until_rank_ok(
			N = 3L,
			d = 1L,
			T = 5L,
			G = 3L,
			distribution = "gaussian",
			guarantee_rank_condition = FALSE,
			assignment_coefs = assignment_coefs,
			max_iters = 2L,
			label = "auxiliary "
		),
		error = function(e) e
	)
	expect_s3_class(e, "error")
	expect_null(call_of(e))
	expect_match(
		msg_of(e),
		"Failed to draw auxiliary cohort assignments satisfying a non-empty count in every cohort (min count >= 1) after 2 attempts",
		fixed = TRUE
	)
})

test_that(".retry_until_rank_ok() appends effective interaction_strength on exhaustion (#467)", {
	assignment_coefs <- fetwfe:::.gen_assignment_coefs(
		G = 3L,
		d = 2L,
		type = "multinomial",
		strength = 1.0,
		interactions = list(c(1L, 2L)),
		interaction_strength = 0.5,
		seed = 1L
	)
	set.seed(4665L)
	e <- tryCatch(
		fetwfe:::.retry_until_rank_ok(
			N = 4L,
			d = 2L,
			T = 5L,
			G = 3L,
			distribution = "gaussian",
			guarantee_rank_condition = TRUE,
			assignment_coefs = assignment_coefs,
			max_iters = 2L,
			label = ""
		),
		error = function(e) e
	)
	expect_s3_class(e, "error")
	expect_null(call_of(e))
	expect_match(
		msg_of(e),
		"(effective assignment_interaction_strength = 0.5; consider lowering it or assignment_strength.)",
		fixed = TRUE
	)
})

test_that("genAssignments() validates d before advancing .Random.seed when guarantee_rank_condition = TRUE (#467)", {
	set.seed(4671L)
	s0 <- .Random.seed
	e_na <- tryCatch(
		fetwfe:::genAssignments(
			N = 10,
			G = 2,
			guarantee_rank_condition = TRUE,
			d = NA
		),
		error = function(e) e
	)
	expect_s3_class(e_na, "error")
	expect_match(msg_of(e_na), "all(!is.na(d)) is not TRUE", fixed = TRUE)
	expect_identical(.Random.seed, s0)

	set.seed(4672L)
	s1 <- .Random.seed
	e_neg <- tryCatch(
		fetwfe:::genAssignments(
			N = 10,
			G = 2,
			guarantee_rank_condition = TRUE,
			d = -1
		),
		error = function(e) e
	)
	expect_s3_class(e_neg, "error")
	expect_match(msg_of(e_neg), "d >= 0 is not TRUE", fixed = TRUE)
	expect_identical(.Random.seed, s1)
})

test_that("genAssignments() permits d = NA when guarantee_rank_condition = FALSE and stays deterministic (#467)", {
	set.seed(4674L)
	res_no_grc <- fetwfe:::genAssignments(
		N = 20,
		G = 2,
		guarantee_rank_condition = FALSE,
		d = NA
	)
	expect_type(res_no_grc, "integer")
	expect_length(res_no_grc, 3L)
	expect_identical(sum(res_no_grc), 20L)
	expect_true(all(res_no_grc >= 1L))

	set.seed(4673L)
	res_grc_1 <- fetwfe:::genAssignments(
		N = 20,
		G = 2,
		guarantee_rank_condition = TRUE,
		d = 1
	)
	set.seed(4673L)
	res_grc_2 <- fetwfe:::genAssignments(
		N = 20,
		G = 2,
		guarantee_rank_condition = TRUE,
		d = 1
	)
	expect_type(res_grc_1, "integer")
	expect_length(res_grc_1, 3L)
	expect_identical(sum(res_grc_1), 20L)
	expect_true(all(res_grc_1 >= 2L))
	expect_identical(res_grc_1, res_grc_2)
})

test_that("genAssignments() keeps d stopifnot() checks outside its while loop (#467)", {
	fn_body <- body(fetwfe:::genAssignments)
	while_nodes <- list()
	.ns_walk_ast(fn_body, function(node, ancestors) {
		if (.ns_is_call_to(node, "while")) {
			while_nodes[[length(while_nodes) + 1L]] <<- node
		}
	})
	expect_length(while_nodes, 1L)

	dep_opts <- c("keepInteger", "keepNA")
	body_src <- paste(
		deparse(fn_body, width.cutoff = 500L, control = dep_opts),
		collapse = "\n"
	)
	while_src <- paste(
		deparse(while_nodes[[1L]], width.cutoff = 500L, control = dep_opts),
		collapse = "\n"
	)

	expect_true(grepl("all(!is.na(d))", body_src, fixed = TRUE))
	expect_true(grepl("d >= 0", body_src, fixed = TRUE))
	expect_false(grepl("all(!is.na(d))", while_src, fixed = TRUE))
	expect_false(grepl("d >= 0", while_src, fixed = TRUE))
})
