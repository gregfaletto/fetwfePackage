# Label-free CV fold ordering and invariance under unit relabeling and response
# transformations.

skip_on_cran()

# Constant design so response keys alone decide the order.
.ord524_const_X <- function(N, T) {
	matrix(1, N * T, 1L)
}

# Unit-major row indices for `units`.
.ord524_rows <- function(units, T) {
	rep((units - 1L) * T, each = T) + rep.int(seq_len(T), length(units))
}

# Response block and first design row at each rank of `ord`.
.ord524_at_rank <- function(ord, X, y, T) {
	list(
		y = if (is.null(y)) NULL else y[.ord524_rows(ord, T)],
		X = X[(ord - 1L) * T + 1L, , drop = FALSE]
	)
}

test_that(".cv_unit_order() permutes with the units: the data at each rank is unchanged (#524)", {
	set.seed(5240)
	T <- 3L

	N <- 30L
	X <- matrix(stats::rnorm(N * T * 2L), N * T, 2L)
	y <- stats::rnorm(N * T)
	o <- .cv_unit_order(X, N, T, y)
	o_x <- .cv_unit_order(X, N, T)
	for (k in 1:5) {
		rows <- .ord524_rows(sample(N), T)
		Xp <- X[rows, , drop = FALSE]
		yp <- y[rows]
		expect_identical(
			.ord524_at_rank(.cv_unit_order(Xp, N, T, yp), Xp, yp, T),
			.ord524_at_rank(o, X, y, T)
		)
		# Design key alone (as used by .cv_lambda_node()).
		expect_identical(
			.ord524_at_rank(.cv_unit_order(Xp, N, T), Xp, NULL, T),
			.ord524_at_rank(o_x, X, NULL, T)
		)
	}

	# Identical units (1 and N) can swap under permutation; compare data by rank.
	N <- 40L
	X <- matrix(rep(sample(0:1, N, replace = TRUE), each = T), N * T, 1L)
	y <- stats::rpois(N * T, 3)
	y[.ord524_rows(N, T)] <- y[.ord524_rows(1L, T)]
	X[.ord524_rows(N, T), ] <- X[.ord524_rows(1L, T), ]
	o <- .cv_unit_order(X, N, T, y)
	for (k in 1:5) {
		rows <- .ord524_rows(sample(N), T)
		Xp <- X[rows, , drop = FALSE]
		yp <- y[rows]
		expect_identical(
			.ord524_at_rank(.cv_unit_order(Xp, N, T, yp), Xp, yp, T),
			.ord524_at_rank(o, X, y, T)
		)
	}
})

test_that(".cv_unit_order() is unchanged by a positive rescaling or a shift of the response (#524)", {
	set.seed(5241)
	N <- 30L
	T <- 4L
	X <- matrix(stats::rnorm(N * T), N * T, 1L)
	y <- stats::rnorm(N * T)
	o <- .cv_unit_order(X, N, T, y)
	expect_identical(.cv_unit_order(X, N, T, 3 * y + 100), o)
	expect_identical(.cv_unit_order(X, N, T, 7.1 * y - 2), o)

	# Constant design isolates response keys and tie-breaks.
	Xc <- .ord524_const_X(N, T)
	yc <- stats::rpois(N * T, 2)
	oc <- .cv_unit_order(Xc, N, T, yc)
	expect_identical(.cv_unit_order(Xc, N, T, 3 * yc + 100), oc)
	expect_identical(.cv_unit_order(Xc, N, T, 7.1 * yc - 2), oc)
})

test_that(".cv_unit_order() is unchanged by negating a response with no exact mirror twins (#524)", {
	# Units 1 and 2 match in |dev| and differ in sign at t = 3; unit 3 centers mean.
	y <- c(0, 1, 2, 0, 1, -2, 0, -2, 0)
	X <- .ord524_const_X(3L, 3L)
	expect_identical(
		.cv_unit_order(X, 3L, 3L, -y),
		.cv_unit_order(X, 3L, 3L, y)
	)
})

test_that(".cv_unit_order() rounds each key to 10 digits of its scale (#524)", {
	X <- .ord524_const_X(4L, 2L)

	# Below quantum (2^-50 absorbed): period 2 decides; negative mirror twin first.
	u1 <- c(0.75 + 2^-50, -0.25)
	u2 <- c(0.75, -0.5)
	expect_identical(
		.cv_unit_order(X, 4L, 2L, c(u1, u2, -u1, -u2)),
		c(3L, 1L, 4L, 2L)
	)

	# Above quantum (2^-31 survives): period 1 decides.
	u1 <- c(1, -0.25)
	u2 <- c(1 - 2^-31, -0.5)
	expect_identical(
		.cv_unit_order(X, 4L, 2L, c(u1, u2, -u1, -u2)),
		c(4L, 2L, 3L, 1L)
	)

	# Design key above quantum (2^-31) beats signed key.
	expect_identical(
		.cv_unit_order(
			matrix(c(1, 1, 1 - 2^-31, 1 - 2^-31), 4L, 1L),
			2L,
			2L,
			c(-1, 1, 1, -1)
		),
		c(2L, 1L)
	)

	# Design key below quantum (2^-50) ties, so signed key decides.
	expect_identical(
		.cv_unit_order(
			matrix(c(1, 1, 1 - 2^-50, 1 - 2^-50), 4L, 1L),
			2L,
			2L,
			c(-1, 1, 1, -1)
		),
		c(1L, 2L)
	)
})

test_that(".cv_unit_order() breaks ties by the design, then the sign-normalized and signed deviations (#524)", {
	# Design key beats signed key regardless of input order.
	Xd <- matrix(c(2, 2, 1, 1), 4L, 1L)
	expect_identical(.cv_unit_order(Xd, 2L, 2L, c(-1, 1, 1, -1)), c(2L, 1L))
	expect_identical(
		.cv_unit_order(
			Xd[c(3, 4, 1, 2), , drop = FALSE],
			2L,
			2L,
			c(1, -1, -1, 1)
		),
		c(1L, 2L)
	)

	# Design key takes precedence over sign-normalized key.
	expect_identical(
		.cv_unit_order(
			matrix(rep(c(2, 1, 2, 2), each = 2L), 8L, 1L),
			4L,
			2L,
			c(1, -1, 1, 1, -1, 1, -1, -1)
		),
		c(2L, 3L, 1L, 4L)
	)

	# Sign-normalized key breaks absolute + design ties (unit 3 centers mean).
	X3 <- .ord524_const_X(3L, 3L)
	y <- c(0, -1, 2, 0, -1, -2, 0, 2, 0)
	expect_identical(.cv_unit_order(X3, 3L, 3L, y), c(1L, 2L, 3L))
	expect_identical(
		.cv_unit_order(X3, 3L, 3L, y[c(4:6, 1:3, 7:9)]),
		c(2L, 1L, 3L)
	)

	# Exact mirror twins: negative first deviation sorts first.
	X2 <- .ord524_const_X(2L, 2L)
	expect_identical(.cv_unit_order(X2, 2L, 2L, c(1, -2, -1, 2)), c(2L, 1L))
	expect_identical(.cv_unit_order(X2, 2L, 2L, c(-1, 2, 1, -2)), c(1L, 2L))

	# Complete tie preserves input order.
	expect_identical(
		.cv_unit_order(.ord524_const_X(3L, 2L), 3L, 2L, c(1, -1, 1, -1, 0, 0)),
		c(3L, 1L, 2L)
	)
})

test_that(".cv_row_folds() and .cv_unit_folds() assign the seeded draw over the order (#524)", {
	N <- 6L
	T <- 3L
	K <- 4L
	n <- N * T + 2L # +2 mimics ridge pseudo-rows
	draw_rows <- function(seed) {
		set.seed(seed)
		f <- sample(1:n %% K)
		f[f == 0] <- K
		f
	}
	draw_units <- function(seed) {
		set.seed(seed)
		sample(rep(seq_len(K), length.out = N))
	}

	set.seed(5242)
	expect_identical(
		.cv_row_folds(n = n, N = N, T = T, K = K, ord = seq_len(N)),
		draw_rows(5242)
	)
	set.seed(5242)
	expect_identical(.cv_unit_folds(N, K, seq_len(N)), draw_units(5242))

	# Non-involution cycle: rank-r draws map to unit ord[r]; tail rows stay fixed.
	ord <- c(2:N, 1L)
	f <- draw_rows(5243)
	expected <- f
	for (r in seq_len(N)) {
		expected[(ord[r] - 1L) * T + seq_len(T)] <- f[(r - 1L) * T + seq_len(T)]
	}
	# Confirm inverse mapping differs so the comparison discriminates.
	expect_false(identical(
		expected,
		f[c(.ord524_rows(ord, T), (N * T + 1L):n)]
	))
	set.seed(5243)
	folds <- .cv_row_folds(n = n, N = N, T = T, K = K, ord = ord)
	expect_identical(folds, expected)
	expect_setequal(folds, seq_len(K))
	expect_identical(folds[(N * T + 1L):n], f[(N * T + 1L):n])

	d <- draw_units(5244)
	expected <- d
	for (r in seq_len(N)) {
		expected[ord[r]] <- d[r]
	}
	expect_false(identical(expected, d[ord]))
	set.seed(5244)
	folds <- .cv_unit_folds(N, K, ord)
	expect_identical(folds, expected)
	expect_setequal(folds, seq_len(K))
})

# Supply noise variances or skip GLS to avoid REML order sensitivity (#535).
# Female subset of bacondecomp::divorce.
.div524_data <- NULL
if (requireNamespace("bacondecomp", quietly = TRUE)) {
	.div524_data <- local({
		data("divorce", package = "bacondecomp", envir = environment())
		divorce[divorce$sex == 2, ]
	})
}

.div524_ids <- function() {
	postal <- sort(unique(.div524_data$st))
	full <- c(datasets::state.name, "District of Columbia")
	list(
		postal = stats::setNames(postal, postal),
		names = stats::setNames(
			full[match(postal, c(datasets::state.abb, "DC"))],
			postal
		),
		reversed = stats::setNames(
			sprintf("r%02d", rev(seq_along(postal))),
			postal
		)
	)
}

# Under gls = FALSE, omit variances and ridge (fetwfe() rejects add_ridge there).
.div524_fit <- function(est, ids, gls = TRUE, a = 1, b = 0) {
	d <- .div524_data
	d$st <- unname(ids[d$st])
	d$suiciderate_elast_jag <- a * d$suiciderate_elast_jag + b
	args <- list(
		pdata = d,
		time_var = "year",
		unit_var = "st",
		treatment = "changed",
		covs = c("murderrate", "lnpersinc", "afdcrolls"),
		response = "suiciderate_elast_jag",
		q = 0.5
	)
	if (gls) {
		args$sig_eps_sq <- a^2 * 0.0344
		args$sig_eps_c_sq <- a^2 * 0.1507
		args$add_ridge <- TRUE
	} else {
		args$gls <- FALSE
	}
	# Warns on first-period-treated states and murderrate drop.
	suppressWarnings(do.call(est, args))
}

.div524_ref <- NULL
if (!is.null(.div524_data)) {
	.div524_ref <- list(
		fetwfe = .div524_fit(fetwfe, .div524_ids()$postal),
		betwfe = .div524_fit(betwfe, .div524_ids()$postal)
	)
}

test_that("fetwfe() on divorce does not change when the states are relabeled (#524)", {
	skip_if_not_installed("bacondecomp")
	ids <- .div524_ids()
	ref <- .div524_ref$fetwfe
	for (lab in c("names", "reversed")) {
		fit <- .div524_fit(fetwfe, ids[[lab]])
		expect_equal(fit$att_hat, ref$att_hat, info = lab)
		expect_equal(fit$att_se, ref$att_se, info = lab)
		expect_equal(fit$beta_hat, ref$beta_hat, info = lab)
	}
})

test_that("betwfe() on divorce does not change when the states are relabeled (#524)", {
	skip_if_not_installed("bacondecomp")
	ids <- .div524_ids()
	ref <- .div524_ref$betwfe
	for (lab in c("names", "reversed")) {
		fit <- .div524_fit(betwfe, ids[[lab]])
		expect_equal(fit$att_hat, ref$att_hat, info = lab)
		expect_equal(fit$att_se, ref$att_se, info = lab)
		expect_equal(fit$beta_hat, ref$beta_hat, info = lab)
	}
})

test_that("fetwfe(gls = FALSE) on divorce does not change when the states are relabeled (#524)", {
	skip_if_not_installed("bacondecomp")
	ids <- .div524_ids()
	ref <- .div524_fit(fetwfe, ids$postal, gls = FALSE)
	expect_true(is.na(ref$att_se))
	for (lab in c("names", "reversed")) {
		fit <- .div524_fit(fetwfe, ids[[lab]], gls = FALSE)
		expect_equal(fit$att_hat, ref$att_hat, info = lab)
		expect_equal(fit$beta_hat, ref$beta_hat, info = lab)
	}
})

test_that("fetwfe() and betwfe() on divorce follow y -> a * y + b, with the variances scaled by a^2 (#524)", {
	skip_if_not_installed("bacondecomp")
	# gls = FALSE is not scale-equivariant (#490).
	ids <- .div524_ids()
	ests <- list(fetwfe = fetwfe, betwfe = betwfe)
	for (est in names(ests)) {
		for (ab in list(c(-1, 0), c(2, 5))) {
			fit <- .div524_fit(ests[[est]], ids$postal, a = ab[1], b = ab[2])
			expect_equal(
				fit$att_hat / ab[1],
				.div524_ref[[est]]$att_hat,
				info = sprintf("%s, a = %g, b = %g", est, ab[1], ab[2])
			)
		}
	}
})

.sim524 <- local({
	cf <- genCoefs(G = 3, T = 8, d = 0, density = 0.5, eff_size = 2, seed = 7)
	simulateData(cf, N = 80, sig_eps_sq = 1, sig_eps_c_sq = 1, seed = 8)
})

.sim524_fit <- function(
	y = .sim524$pdata[[.sim524$response]],
	ids = NULL,
	k = 1
) {
	pd <- .sim524$pdata
	pd[[.sim524$response]] <- k * y
	if (!is.null(ids)) {
		pd[[.sim524$unit_var]] <- unname(ids[pd[[.sim524$unit_var]]])
	}
	fetwfe(
		pdata = pd,
		time_var = .sim524$time_var,
		unit_var = .sim524$unit_var,
		treatment = .sim524$treatment,
		response = .sim524$response,
		sig_eps_sq = k^2,
		sig_eps_c_sq = k^2,
		verbose = FALSE
	)
}

.sim524_relabel <- function() {
	units <- unique(.sim524$pdata[[.sim524$unit_var]])
	stats::setNames(sprintf("id%03d", sample(length(units))), units)
}

.sim524_count <- function() {
	pmax(round(.sim524$pdata[[.sim524$response]] + 3), 0)
}

test_that("fetwfe() on a simulated panel does not change when the units are relabeled (#524)", {
	ref <- .sim524_fit()
	set.seed(5247)
	for (k in 1:3) {
		fit <- .sim524_fit(ids = .sim524_relabel())
		expect_equal(fit$att_hat, ref$att_hat, info = paste("relabeling", k))
		expect_equal(fit$att_se, ref$att_se, info = paste("relabeling", k))
		expect_equal(fit$beta_hat, ref$beta_hat, info = paste("relabeling", k))
	}
})

test_that("fetwfe() on a count outcome does not change when the units are relabeled (#524)", {
	y <- .sim524_count()
	ref <- .sim524_fit(y)
	set.seed(5248)
	for (k in 1:6) {
		fit <- .sim524_fit(y, ids = .sim524_relabel())
		expect_equal(fit$att_hat, ref$att_hat, info = paste("relabeling", k))
		expect_equal(fit$att_se, ref$att_se, info = paste("relabeling", k))
		expect_equal(fit$beta_hat, ref$beta_hat, info = paste("relabeling", k))
	}
})

test_that("fetwfe() on a count outcome follows a positive rescaling of the response (#524)", {
	y <- .sim524_count()
	expect_equal(.sim524_fit(y, k = 3)$att_hat / 3, .sim524_fit(y)$att_hat)
})
