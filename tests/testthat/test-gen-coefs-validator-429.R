# Tests `.validate_gen_coefs_scalars()` (R/gen_coefs.R) through both
# `genCoefs()` and `genCoefsCore()`.
#
# Message literals are required because both doors also carry `stopifnot()`
# backstops on `G < 1`, `T < 2`, and `G > T - 1`; bare `expect_error()` would
# pass on those backstops alone.
#
# Keep `fusion_structure`, `n_signal_cohorts`, `treat_base_levels`, and `R`
# out of these fixtures: `genCoefsCore()` checks all four before
# `.validate_gen_coefs_scalars()` (and checks `fusion_structure` in a different
# order than `genCoefs()`), so a doubly-bad fixture could short-circuit the
# scalar validator or break cross-door parity.

.gcv429_base <- list(G = 3, T = 5, d = 2, density = 0.5, eff_size = 1)

.gcv429_T_msg <- "T must be a numeric value greater than or equal to 2"
.gcv429_G_msg <-
	"G must be a numeric value greater than or equal to 1 (at least one treated cohort)"
.gcv429_GT_msg <- "G must be less than or equal to T - 1"
.gcv429_d_msg <- "d must be a non-negative numeric value"
.gcv429_dens_msg <- "density must be numeric, greater than 0 and at most 1"
.gcv429_eff_msg <- "eff_size must be a numeric value"

# One row per atomic condition, in source order.
.gcv429_cells <- list(
	list(id = "T not numeric", over = list(T = "5"), lit = .gcv429_T_msg),
	list(id = "T length != 1", over = list(T = c(5, 6)), lit = .gcv429_T_msg),
	list(id = "T NA", over = list(T = NA_real_), lit = .gcv429_T_msg),
	list(id = "T < 2", over = list(T = 1), lit = .gcv429_T_msg),
	list(id = "G not numeric", over = list(G = "3"), lit = .gcv429_G_msg),
	list(id = "G length != 1", over = list(G = c(2, 3)), lit = .gcv429_G_msg),
	list(id = "G NA", over = list(G = NA_real_), lit = .gcv429_G_msg),
	list(id = "G < 1", over = list(G = 0), lit = .gcv429_G_msg),
	list(id = "G > T - 1", over = list(G = 5, T = 5), lit = .gcv429_GT_msg),
	list(id = "d not numeric", over = list(d = "2"), lit = .gcv429_d_msg),
	list(id = "d length != 1", over = list(d = c(1, 2)), lit = .gcv429_d_msg),
	list(id = "d NA", over = list(d = NA_real_), lit = .gcv429_d_msg),
	list(id = "d < 0", over = list(d = -1), lit = .gcv429_d_msg),
	list(
		id = "density not numeric",
		over = list(density = "0.5"),
		lit = .gcv429_dens_msg
	),
	list(
		id = "density length != 1",
		over = list(density = c(0.4, 0.5)),
		lit = .gcv429_dens_msg
	),
	list(
		id = "density NA",
		over = list(density = NA_real_),
		lit = .gcv429_dens_msg
	),
	list(id = "density <= 0", over = list(density = 0), lit = .gcv429_dens_msg),
	list(
		id = "density > 1",
		over = list(density = 1.1),
		lit = .gcv429_dens_msg
	),
	list(
		id = "eff_size not numeric",
		over = list(eff_size = "1"),
		lit = .gcv429_eff_msg
	),
	list(
		id = "eff_size length != 1",
		over = list(eff_size = c(1, 2)),
		lit = .gcv429_eff_msg
	),
	list(
		id = "eff_size NA",
		over = list(eff_size = NA_real_),
		lit = .gcv429_eff_msg
	)
)

# Run first so an always-error regression cannot leave the negative cells green.
test_that("the unmodified base arguments succeed through both doors (#429 item 9)", {
	gc <- do.call(genCoefs, .gcv429_base)
	expect_s3_class(gc, "FETWFE_coefs")

	core <- do.call(genCoefsCore, .gcv429_base)
	expect_true(is.list(core))
	expect_identical(names(core), c("beta", "theta"))
})

test_that(".validate_gen_coefs_scalars() pins all twenty-one conditions on both doors (#429 item 9)", {
	expect_length(.gcv429_cells, 21L)

	# Capture via tryCatch() + msg_of()/call_of() (helper-condition-accessors.R)
	# so a non-error return (e.g. if `length(eff_size) != 1` is dropped) fails
	# the cell instead of aborting the loop and hiding later cells.
	for (cell in .gcv429_cells) {
		args <- utils::modifyList(.gcv429_base, cell$over)

		e_gc <- tryCatch(do.call(genCoefs, args), error = function(e) e)
		e_core <- tryCatch(do.call(genCoefsCore, args), error = function(e) e)

		expect_true(
			grepl(cell$lit, msg_of(e_gc), fixed = TRUE),
			info = paste("genCoefs:", cell$id, "--", msg_of(e_gc))
		)
		expect_true(
			grepl(cell$lit, msg_of(e_core), fixed = TRUE),
			info = paste("genCoefsCore:", cell$id, "--", msg_of(e_core))
		)

		expect_identical(msg_of(e_gc), msg_of(e_core), info = cell$id)
		expect_null(call_of(e_gc), info = paste("genCoefs:", cell$id))
		expect_null(call_of(e_core), info = paste("genCoefsCore:", cell$id))
	}
})
