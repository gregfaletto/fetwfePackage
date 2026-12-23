# Internal helpers shared by the simulation pipeline.

#' Draw covariates and their long-format expansion
#'
#' Shared between `generateBaseEffects()` and `.generateBaseEffectsCovariate()`.
#'
#' @param N,d,T Integers; units, covariates, and time periods.
#' @param distribution Character; `"gaussian"` or `"uniform"`.
#'
#' @return List with `X` (`N x d`) and row-repeated `X_long` (`(N * T) x d`).
#' @keywords internal
#' @noRd
.drawCovariates <- function(N, d, T, distribution = "gaussian") {
	if (distribution == "gaussian") {
		X <- matrix(rnorm(N * d), nrow = N, ncol = d)
	} else if (distribution == "uniform") {
		# U(-sqrt(3), sqrt(3)) so variance = 1 (matches standard normal).
		a <- sqrt(3)
		X <- matrix(runif(N * d, min = -a, max = a), nrow = N, ncol = d)
	} else {
		stop("Unsupported distribution. Please choose 'gaussian' or 'uniform'.")
	}
	X_long <- X[rep(seq_len(N), each = T), , drop = FALSE]
	list(X = X, X_long = X_long)
}


#' Generate Base Fixed Effects and Covariates for Simulation
#'
#' Marginal-cohort-assignment path (cohort assignment independent of
#' covariates); sibling of `.generateBaseEffectsCovariate()`.
#'
#' @param N,d,T,G Integers; units, covariates, time periods, treated cohorts.
#' @param distribution Character; `"gaussian"` (default) or `"uniform"` on
#'   \eqn{[-\sqrt{3}, \sqrt{3}]}.
#' @param guarantee_rank_condition Logical (default `FALSE`); if `TRUE`, ensure
#'   at least `d + 1` units per cohort for full column rank.
#'
#' @return List with `cohort_fe`, `time_fe`, `X_long`, `assignments`, and
#'   `cohort_inds`.
#' @keywords internal
#' @noRd
generateBaseEffects <- function(
	N,
	d,
	T,
	G,
	distribution = "gaussian",
	guarantee_rank_condition = FALSE
) {
	ret <- genCohortTimeFE(
		N = N,
		T = T,
		G = G,
		d = d,
		guarantee_rank_condition = guarantee_rank_condition
	)

	cov <- .drawCovariates(N = N, d = d, T = T, distribution = distribution)
	X_long <- cov$X_long

	stopifnot(ncol(ret$cohort_fe) == G)

	return(list(
		cohort_fe = ret$cohort_fe,
		time_fe = ret$time_fe,
		X_long = X_long,
		assignments = ret$assignments,
		cohort_inds = ret$inds
	))
}


#' Generate Base Fixed Effects and Covariates under Covariate-Dependent Cohort Assignment
#'
#' Sibling of `generateBaseEffects()` for non-marginal `assignment_type`
#' (`"multinomial"` / `"ordered"`). Draws cohort labels via
#' `.sample_cohort_assignments()` and sorts units by drawn cohort label to
#' preserve the row-block structure expected by downstream consumers
#' (`prepXints()`, cohort-block indexing in `simulateDataCore()`).
#'
#' @param N,d,T,G Integers (`d >= 1`).
#' @param distribution Character; `"gaussian"` or `"uniform"`.
#' @param guarantee_rank_condition Logical; require at least `d + 1` units per
#'   cohort (up to `max_iters` retries).
#' @param assignment_coefs Non-`NULL` object from `.gen_assignment_coefs()`.
#' @param max_iters Integer; maximum retries (default `100L`).
#'
#' @return Same shape as `generateBaseEffects()`, with `X_long` sorted to match
#'   `cohort_fe`'s row-block order.
#' @keywords internal
#' @noRd
.generateBaseEffectsCovariate <- function(
	N,
	d,
	T,
	G,
	distribution,
	guarantee_rank_condition,
	assignment_coefs,
	max_iters = 100L
) {
	stopifnot(!is.null(assignment_coefs))
	stopifnot(d >= 1)
	stopifnot(N >= (G + 1))
	if (guarantee_rank_condition) {
		stopifnot(N >= (G + 1) * (d + 1))
	}

	# RNG state advances per retry iteration (deterministic given initial seed).
	res <- .retry_until_rank_ok(
		N = N,
		d = d,
		T = T,
		G = G,
		distribution = distribution,
		guarantee_rank_condition = guarantee_rank_condition,
		assignment_coefs = assignment_coefs,
		max_iters = max_iters,
		label = ""
	)
	X <- res$X
	W <- res$W
	counts <- res$counts

	# Sort units by W (exchangeable, so joint distribution is unchanged) to
	# restore the row-block invariant expected downstream.
	ord <- order(W)
	W <- W[ord]
	X <- X[ord, , drop = FALSE]
	X_long <- X[rep(seq_len(N), each = T), , drop = FALSE]

	assignments <- counts
	stopifnot(sum(assignments) == N)
	stopifnot(length(assignments) == G + 1L)

	cohort_fe <- matrix(0, N * T, G)
	inds <- list()
	first_ind_g <- assignments[1] * T + 1
	for (g in seq_len(G)) {
		last_ind_g <- first_ind_g + assignments[g + 1] * T - 1
		cohort_fe[first_ind_g:last_ind_g, g] <- rep(1, assignments[g + 1] * T)
		inds[[g]] <- first_ind_g:last_ind_g
		first_ind_g <- last_ind_g + 1
	}
	stopifnot(last_ind_g == N * T)

	time_fe <- matrix(0, N * T, T - 1)
	for (t in seq_len(T - 1)) {
		rows_t <- (0:(N - 1)) * T + t + 1
		time_fe[rows_t, t] <- rep(1, N)
	}

	list(
		cohort_fe = cohort_fe,
		time_fe = time_fe,
		X_long = X_long,
		assignments = assignments,
		cohort_inds = inds
	)
}


#' Generate Cohort and Time Fixed Effects Matrices
#'
#' Creates `NT x G` cohort and `NT x (T - 1)` time (periods `2..T`) dummy
#' matrices in `T`-row unit blocks (never-treated first, then cohorts `1..G`).
#'
#' @param N,T,G,d Integers; panel dimensions and covariate count.
#' @param guarantee_rank_condition Logical (default `FALSE`); if `TRUE`, require
#'   `>= d + 1` units per group (full column rank); otherwise `>= 1` per group
#'   (permitting high-dimensional `p > NT` designs).
#'
#' @return List with `cohort_fe`, `time_fe`, `assignments` (length `G + 1`),
#'   and `inds` (length-`G` list of row indices per treated cohort).
#' @keywords internal
#' @noRd
genCohortTimeFE <- function(N, T, G, d, guarantee_rank_condition = FALSE) {
	# Gate `N >= (G + 1) * (d + 1)` behind `guarantee_rank_condition` so the
	# generator can reach the regularized high-dimensional (p > NT) regime.
	stopifnot(N >= (G + 1))
	if (guarantee_rank_condition) {
		stopifnot(N >= (G + 1) * (d + 1))
	}

	assignments <- genAssignments(
		N = N,
		G = G,
		guarantee_rank_condition = guarantee_rank_condition,
		d = d
	)

	cohort_fe <- matrix(0, N * T, G)
	first_ind_g <- assignments[1] * T + 1

	inds <- list()

	for (g in 1:G) {
		stopifnot(all(cohort_fe[, g] == 0))

		last_ind_g <- first_ind_g + assignments[g + 1] * T - 1

		stopifnot(last_ind_g <= N * T)
		stopifnot(length(first_ind_g:last_ind_g) == assignments[g + 1] * T)
		stopifnot(all(cohort_fe[first_ind_g:last_ind_g, ] == 0))

		cohort_fe[first_ind_g:last_ind_g, g] <- rep(1, assignments[g + 1] * T)
		inds[[g]] <- first_ind_g:last_ind_g
		first_ind_g <- last_ind_g + 1

		stopifnot(length(inds[[g]]) == assignments[g + 1] * T)
	}

	stopifnot(last_ind_g == N * T)

	time_fe <- matrix(0, N * T, T - 1)
	for (t in 1:(T - 1)) {
		stopifnot(all(time_fe[, t] == 0))
		rows_t <- (0:(N - 1)) * T + t + 1
		stopifnot(length(rows_t) == N)
		stopifnot(max(rows_t) <= N * T)
		time_fe[rows_t, t] <- rep(1, N)
	}

	return(list(
		cohort_fe = cohort_fe,
		time_fe = time_fe,
		assignments = assignments,
		inds = inds
	))
}


#' Generate Random Cohort Assignments
#'
#' Assigns `N` units to `G + 1` groups (never-treated + `G` treated cohorts),
#' retrying up to `1,000,000` attempts until every group clears its minimum
#' count before erroring with `N`, `G`, the bar, and the attempt count.
#'
#' @param N,G Integers; total units and treated cohorts.
#' @param guarantee_rank_condition Logical (default `FALSE`); if `TRUE`, `d`
#'   must be provided and each group requires at least `d + 1` units.
#' @param d Optional integer covariate count (required if
#'   `guarantee_rank_condition = TRUE`).
#'
#' @return Integer vector of length `G + 1` summing to `N` (never-treated first).
#' @importFrom stats rmultinom
#' @keywords internal
#' @noRd
genAssignments <- function(N, G, guarantee_rank_condition = FALSE, d = NA) {
	stopifnot(N >= G + 1)
	if (guarantee_rank_condition) {
		stopifnot(all(!is.na(d)))
		stopifnot(d >= 0)
	}
	# Rejection sampling: callers' `N >= G + 1` / `N >= (G + 1) * (d + 1)`
	# guarantee only achievability, not tractability (at N = G + 1,
	# P(success) = (G+1)! / (G+1)^(G+1)). Cap retries without changing the draw
	# stream for inputs that terminate.
	max_tries <- 1000000L
	tries <- 0L
	pass_condition <- FALSE
	while (!pass_condition) {
		tries <- tries + 1L
		if (tries > max_tries) {
			if (guarantee_rank_condition) {
				# Render the NUMBER, never the symbolic `d + 1`:
				# tests/testthat/test-simulate-data-highdim-293.R matches
				# "d \\+ 1" to prove the callers' up-front stopifnot() fired,
				# not this cap.
				bar_desc <- sprintf("at least %s units", d + 1)
				# ONE percent sign, not two: `suggestion` is substituted into
				# `%s` below (not a format string), and sprintf() does not
				# re-scan substituted arguments, so `%%` would print as `25%%`.
				#
				# Keep the headroom hedged: 25% more N is usually enough at
				# small G, not at larger G. Do not restore a flat "25% is
				# enough".
				suggestion <- paste0(
					"Try a larger N -- 25% more is usually enough at small G, ",
					"and the headroom needed grows with G -- or set ",
					"guarantee_rank_condition = FALSE."
				)
			} else {
				bar_desc <- "at least one unit"
				suggestion <- "Try a larger N."
			}
			stop(
				sprintf(
					# `%s` for N, G, G + 1, and d + 1 (not guaranteed integral;
					# sprintf("%d", 31.5) errors). `%d` is right for max_tries
					# alone; keep its `L` suffix so switching to `%s` wouldn't
					# render `1e+06`.
					paste0(
						"Could not draw cohort assignments giving every one ",
						"of the %s groups %s in %d attempts, at ",
						"N = %s and G = %s. %s"
					),
					G + 1,
					bar_desc,
					max_tries,
					N,
					G,
					suggestion
				),
				call. = FALSE
			)
		}
		assignments <- rmultinom(
			n = 1,
			size = N,
			prob = rep(1 / (G + 1), G + 1)
		)[,
			1
		]
		pass_condition <- all(assignments >= 1)
		if (guarantee_rank_condition) {
			pass_condition <- all(assignments >= d + 1)
		}
	}

	stopifnot(sum(assignments) == N)
	stopifnot(all(assignments >= 1))
	if (guarantee_rank_condition) {
		stopifnot(all(assignments >= d + 1))
	}
	stopifnot(length(assignments) == G + 1)
	return(assignments)
}


#' Generate Treatment Variable Matrix for Simulations
#'
#' Creates a matrix of treatment dummy variables for simulated panel data.
#' Treatment starts at period g+1 for cohort g.
#'
#' @param n_treats Integer. Total number of unique treatment (cohort x time) effects.
#'   Calculated as \eqn{T \times G - G(G+1)/2}.
#' @param N Integer. Number of units.
#' @param T Integer. Number of time periods.
#' @param G Integer. Number of treated cohorts.
#' @param assignments Integer vector from \code{genAssignments}, indicating unit counts
#'   per cohort (including never-treated).
#' @param cohort_inds List from \code{genCohortTimeFE}, containing row indices for each cohort.
#' @param N_UNTREATED Integer. Number of never-treated units.
#' @param first_inds_test Integer vector. Pre-calculated indices of the first treatment
#'   effect for each cohort (used for assertion).
#'
#' @return A list containing:
#'   \item{treat_mat_long}{An NT x n_treats matrix of treatment dummy variables.
#'     Each column corresponds to a specific cohort-time treatment indicator.}
#'   \item{first_inds}{An integer vector of length G, where `first_inds[g]` is the
#'     column index in `treat_mat_long` corresponding to the first treatment period
#'     for cohort g.}
#' @keywords internal
#' @noRd
genTreatVarsSim <- function(
	n_treats,
	N,
	T,
	G,
	assignments,
	cohort_inds,
	N_UNTREATED,
	first_inds_test
) {
	treat_mat_long <- matrix(0, N * T, n_treats)
	treat_ind <- 0
	total_feats_added <- 0
	first_inds <- rep(as.integer(NA), G)

	stopifnot(length(cohort_inds) == G)
	stopifnot(length(assignments) == G + 1)
	stopifnot(min(cohort_inds[[1]]) == N_UNTREATED * T + 1)

	all_inds_so_far <- integer()

	for (g in 1:G) {
		n_treats_g <- T - g

		stopifnot(length(cohort_inds[[g]]) == assignments[g + 1] * T)

		counter <- 0L

		for (t in (g + 1):T) {
			treat_ind <- treat_ind + 1

			stopifnot(treat_ind <= n_treats)

			if (t == g + 1) {
				# Keep `first_inds` integer (`treat_ind + 1` is double) so
				# `identical(first_inds, first_inds_test)` holds below.
				first_inds[g] <- as.integer(treat_ind)

				stopifnot(treat_ind == first_inds_test[g])
			}

			first_ind_g <- min(cohort_inds[[g]]) + t - (g + 1) + g

			stopifnot(first_ind_g >= min(cohort_inds[[g]]))

			last_ind_g <- first_ind_g + (assignments[g + 1] - 1) * T

			stopifnot(last_ind_g <= max(cohort_inds[[g]]))
			stopifnot(
				(last_ind_g - first_ind_g) / T ==
					round((last_ind_g - first_ind_g) / T)
			)
			stopifnot((last_ind_g - first_ind_g) / T == assignments[g + 1] - 1)

			g_inds <- seq(first_ind_g, last_ind_g, by = T)

			all_inds_so_far <- c(all_inds_so_far, g_inds)

			stopifnot(length(g_inds) == assignments[g + 1])
			stopifnot(all(treat_mat_long[, treat_ind] == 0))

			treat_mat_long[g_inds, treat_ind] <- 1
			total_feats_added <- total_feats_added + 1
			counter <- counter + 1
		}

		stopifnot(counter == n_treats_g)

		treat_inds_g <- first_inds[g]:(first_inds[g] + length((g + 1):T) - 1)

		stopifnot(all(treat_inds_g <= n_treats))
		stopifnot(length(treat_inds_g) == n_treats_g)
		stopifnot(all(
			colSums(treat_mat_long[, treat_inds_g, drop = FALSE]) ==
				assignments[g + 1]
		))

		if (g < G) {
			stopifnot(last_ind_g == min(cohort_inds[[g + 1]]) - 1)
			stopifnot(last_ind_g == max(cohort_inds[[g]]))
		}
	}

	stopifnot(max(g_inds) == N * T)

	stopifnot(all(colSums(treat_mat_long) >= 1))
	stopifnot(total_feats_added == n_treats)

	stopifnot(all(!is.na(first_inds)))
	stopifnot(length(first_inds) == length(unique(first_inds)))
	stopifnot(first_inds[1] == 1)

	stopifnot(identical(first_inds, first_inds_test))

	return(list(treat_mat_long = treat_mat_long, first_inds = first_inds))
}


#' Generate Random Signs
#'
#' Generates a vector of -1s and 1s, with a specified probability for 1.
#'
#' @param n Integer. Number of signs to generate.
#' @param prob Numeric. Probability of generating a 1 (otherwise -1).
#'
#' @return An integer vector of length n containing -1s and 1s.
#' @importFrom stats rbinom
#' @keywords internal
#' @noRd
rfunc <- function(n, prob) {
	vec <- rbinom(n = n, size = 1, prob = prob)
	vec[vec == 0] <- -1
	stopifnot(all(vec %in% c(-1, 1)))
	return(vec)
}


#' Test Inputs for Random Data Generation
#'
#' Validates dimensions and `length(beta)` for `simulateDataCore()` (full design
#' matrix with all interactions).
#'
#' @param beta Numeric true coefficient vector.
#' @param G,T,d,N Integers; treated cohorts, periods, covariates, units.
#' @param sig_eps_sq,sig_eps_c_sq Numeric idiosyncratic and unit-level variances.
#'
#' @return List with `num_treats` and `p_expected`.
#' @keywords internal
#' @noRd
testSimulateDataCoreInputs <- function(
	beta,
	G,
	T,
	d,
	N,
	sig_eps_sq,
	sig_eps_c_sq
) {
	.assert_scalar_int(
		T,
		"T",
		lo = 2,
		msg = "T must be an integer value greater than or equal to 2"
	)
	.assert_scalar_int(
		G,
		"G",
		lo = 1,
		msg = "G must be an integer value greater than or equal to 1"
	)
	stopifnot(G <= T - 1)
	.assert_scalar_int(
		d,
		"d",
		lo = 0,
		msg = "d must be a non-negative integer value"
	)
	.assert_scalar_int(
		N,
		"N",
		lo = 1,
		msg = "N must be a positive integer value"
	)
	stopifnot(N >= G + 1)
	.assert_scalar_numeric(
		sig_eps_sq,
		"sig_eps_sq",
		lo = 0,
		lo_inclusive = FALSE,
		msg = "sig_eps_sq must be a positive numeric value"
	)
	.assert_scalar_numeric(
		sig_eps_c_sq,
		"sig_eps_c_sq",
		lo = 0,
		msg = "sig_eps_c_sq must be a non-negative numeric value"
	)

	num_treats <- getNumTreats(G = G, T = T)
	p_expected <- getP(G = G, T = T, d = d, num_treats = num_treats)

	if (length(beta) != p_expected) {
		stop(sprintf(
			"For gen_ints = TRUE, length(beta) must be %d",
			p_expected
		))
	}

	return(list(num_treats = num_treats, p_expected = p_expected))
}
