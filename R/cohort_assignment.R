# Covariate-dependent cohort-assignment internals for the FETWFE simulator.

#' Validate a non-negative numeric scalar argument (with optional NULL allowance)
#'
#' Shared validator for `assignment_strength` and
#' `assignment_interaction_strength` on `genCoefs()` and `strength` on
#' `.gen_assignment_coefs()`. Errors with a message naming the offending
#' argument.
#'
#' @param x The value to validate.
#' @param name Character; argument name used in the error message.
#' @param allow_null Logical; if `TRUE`, `x = NULL` is accepted (default `FALSE`).
#'
#' @return Invisibly `NULL` (called for its `stop()` side effect).
#'
#' @keywords internal
#' @noRd
.validate_strength_arg <- function(x, name, allow_null = FALSE) {
	.assert_scalar_numeric(
		x,
		name,
		lo = 0,
		allow_null = allow_null,
		msg = sprintf(
			"%s must be a non-negative numeric scalar%s",
			name,
			if (allow_null) " (or NULL)" else ""
		)
	)
	invisible(NULL)
}


#' Generate assignment-coefficient object for covariate-dependent cohorts
#'
#' Returns the (gamma, cutpoints) object that parameterizes the
#' propensity-score model used by `.compute_cohort_prob_matrix()`.
#'
#' Seed-offset convention: callers pass `seed` (typically the main
#' `genCoefs()` seed plus an offset). The package uses three deterministic
#' offsets so that the three random streams stay reproducible and
#' non-colliding:
#'
#'   - `seed`      -> main coefficient vector / theta draw (`genCoefsCore`).
#'   - `seed + 1L` -> assignment coefficients (this function).
#'   - `seed + 2L` -> Monte Carlo integration in `getTes()` for
#'                    `E[pi_g(X)]`.
#'
#' @param G Integer >= 1. Number of treated cohorts.
#' @param d Integer >= 1. Number of covariates. Only called when
#'   `type != "marginal"`, which requires `d >= 1`.
#' @param type Character. One of `"multinomial"` or `"ordered"`. The
#'   `"marginal"` case is handled by the caller and never reaches this
#'   function.
#' @param strength Non-negative numeric. Scales the (otherwise standard
#'   normal) gamma draw. `strength = 0` yields gamma = 0 so the
#'   cohort-probability distribution reduces to uniform 1/(G+1) by
#'   construction.
#' @param interactions Optional list of canonicalized, deduplicated length-2
#'   integer pairs `list(c(j, k), ...)` whose products `X[, j] * X[, k]`
#'   augment the propensity linear predictor. Default `NULL`.
#' @param interaction_strength Optional non-negative numeric scalar scaling the
#'   Gaussian draws of `delta`. Default `NULL` falls through to `strength`.
#' @param seed Optional integer for reproducibility (`NA` or `NULL` uses the
#'   ambient RNG without calling `set.seed()`).
#'
#' @return A list with `type`, `strength`, `coefs`, `interactions`, `delta`,
#'   `interaction_strength`, and (for `"ordered"`) `cutpoints`. For multinomial,
#'   `coefs` is `d x G` (`gamma_0 = 0` implicitly) and `delta` is `K x G` (or
#'   `NULL`). For ordered, `coefs` is length `d`, `delta` is length `K` (or
#'   `NULL`), and `cutpoints` is length `G`.
#'
#' @details
#' Ordered cutpoints solve
#' `E_X[plogis(alpha_g - gamma^T X - delta^T X_int)] = g / (G + 1)` via
#' `uniroot()` over a Monte Carlo reference sample (McCullagh proportional-odds
#' subtraction convention: high linpred shifts mass toward never-treated, low
#' toward earliest-adopting). The `uniroot()` interval `c(-200, 200)`
#' accommodates high-strength stress tests (linpred scales with
#' `strength * sqrt(d)`). Interaction terms remain within Faletto (2025)'s
#' framework because the multinomial-logit MLE with interaction features still
#' satisfies Assumption (Psi-IF) via M-estimator theory.
#'
#' @keywords internal
#' @noRd
.gen_assignment_coefs <- function(
	G,
	d,
	type,
	strength,
	interactions = NULL,
	interaction_strength = NULL,
	seed = NULL
) {
	.validate_strength_arg(strength, "assignment_strength")
	if (!(type %in% c("multinomial", "ordered"))) {
		stop(sprintf(
			"Internal error: .gen_assignment_coefs() called with type = '%s'",
			type
		))
	}
	if (d < 1) {
		stop(
			"Covariate-dependent cohort assignment requires d >= 1 (at least one covariate)"
		)
	}
	.apply_seed(seed)
	K <- if (is.null(interactions)) 0L else length(interactions)
	effective_int_strength <- if (is.null(interaction_strength)) {
		strength
	} else {
		interaction_strength
	}
	if (type == "multinomial") {
		coefs_mat <- matrix(
			rnorm(d * G) * strength,
			nrow = d,
			ncol = G
		)
		delta_mat <- if (K > 0L) {
			matrix(
				rnorm(K * G) * effective_int_strength,
				nrow = K,
				ncol = G
			)
		} else {
			NULL
		}
		return(list(
			type = "multinomial",
			strength = strength,
			coefs = coefs_mat,
			interactions = interactions,
			delta = delta_mat,
			interaction_strength = if (K > 0L) effective_int_strength else NULL
		))
	}
	# type == "ordered"
	gamma <- rnorm(d) * strength
	delta <- if (K > 0L) {
		rnorm(K) * effective_int_strength
	} else {
		NULL
	}
	# Root-find alpha_g so mean(plogis(alpha_g - linpred_mc)) = g / (G + 1).
	M_cutpoints <- 5000L
	X_mc <- matrix(
		rnorm(M_cutpoints * d),
		nrow = M_cutpoints,
		ncol = d
	)
	linpred_mc <- as.numeric(X_mc %*% gamma)
	if (K > 0L) {
		X_int_mc <- .build_x_int(X_mc, interactions)
		linpred_mc <- linpred_mc + as.numeric(X_int_mc %*% delta)
	}
	solve_cutpoint <- function(target_prob) {
		stats::uniroot(
			function(alpha) {
				mean(stats::plogis(alpha - linpred_mc)) - target_prob
			},
			interval = c(-200, 200)
		)$root
	}
	cutpoints <- vapply(
		seq_len(G),
		function(g) solve_cutpoint(g / (G + 1)),
		numeric(1)
	)
	list(
		type = "ordered",
		strength = strength,
		coefs = gamma,
		cutpoints = cutpoints,
		interactions = interactions,
		delta = delta,
		interaction_strength = if (K > 0L) effective_int_strength else NULL
	)
}


#' Build the per-pair pairwise-product augmentation matrix `X_int`
#'
#' Returns the `N x K` matrix whose column `k` is `X[, j_k] * X[, k_k]` for
#' pair `k` in `interactions`. Used only inside the propensity model --- the
#' outcome design matrix never sees `X_int`.
#'
#' @param X Numeric matrix, `N x d`.
#' @param interactions List of canonicalized length-2 integer pairs (`NULL` or
#'   empty returns `NULL`).
#' @return Numeric matrix `N x K`, or `NULL`.
#' @keywords internal
#' @noRd
.build_x_int <- function(X, interactions) {
	if (is.null(interactions) || length(interactions) == 0L) {
		return(NULL)
	}
	K <- length(interactions)
	X_int <- matrix(NA_real_, nrow = nrow(X), ncol = K)
	for (k in seq_len(K)) {
		pair <- interactions[[k]]
		X_int[, k] <- X[, pair[1L]] * X[, pair[2L]]
	}
	X_int
}


#' Compute the N x (G + 1) per-unit cohort-probability matrix
#'
#' Given per-unit covariates `X` (an `N x d` matrix) and the
#' `assignment_coefs` object produced by `.gen_assignment_coefs()`,
#' returns an `N x (G + 1)` matrix of cohort probabilities. Column 1 is
#' the never-treated reference cohort; columns `2..R+1` are the
#' treated cohorts `1..R`.
#'
#' Shared by both the sampler (`.sample_cohort_assignments()`) and the
#' MC integrator (`.expected_cohort_probs()`) so the multinomial-softmax
#' and ordered-cumprobs logic lives in exactly one place.
#'
#' @param X Numeric matrix, `N x d`.
#' @param assignment_coefs The list returned by `.gen_assignment_coefs()`.
#'   Must be non-`NULL`; the marginal path is dispatched separately and
#'   never reaches this function (cf. the `simulateDataCore()` dispatch
#'   on `assignment_type`).
#'
#' @return Numeric matrix, `N x (G + 1)`. Each row sums to 1.
#'
#' @keywords internal
#' @noRd
.compute_cohort_prob_matrix <- function(X, assignment_coefs) {
	stopifnot(is.matrix(X))
	stopifnot(!is.null(assignment_coefs))
	type <- assignment_coefs$type
	interactions <- assignment_coefs$interactions
	delta <- assignment_coefs$delta
	has_int <- !is.null(interactions) && length(interactions) > 0L
	if (type == "multinomial") {
		# linpred is N x G; the never-treated reference column is identically 0.
		linpred <- X %*% assignment_coefs$coefs
		if (has_int) {
			X_int <- .build_x_int(X, interactions)
			linpred <- linpred + X_int %*% delta
		}
		log_probs_unnorm <- cbind(0, linpred)
		# Subtract row maxima for numerical stability (invariant under softmax);
		# unname() prevents a column named "na.rm" from binding to pmax().
		row_max <- do.call(pmax, unname(as.data.frame(log_probs_unnorm)))
		probs <- exp(log_probs_unnorm - row_max)
		probs <- probs / rowSums(probs)
		return(probs)
	}
	if (type == "ordered") {
		linpred <- as.numeric(X %*% assignment_coefs$coefs)
		if (has_int) {
			X_int <- .build_x_int(X, interactions)
			linpred <- linpred + as.numeric(X_int %*% delta)
		}
		cutpoints <- assignment_coefs$cutpoints
		# Ordinal scale W' = 1..(G + 1) in adoption order with never-treated
		# last: P(W' <= g | X) = plogis(alpha_g - linpred) (McCullagh
		# subtraction convention: high linpred shifts mass toward later
		# cohorts and never-treated).
		cumprobs <- vapply(
			cutpoints,
			function(a) stats::plogis(a - linpred),
			numeric(length(linpred))
		)
		# vapply() returns a vector when length(linpred) == 1; force matrix shape.
		if (!is.matrix(cumprobs)) {
			cumprobs <- matrix(
				cumprobs,
				nrow = length(linpred),
				ncol = length(cutpoints)
			)
		}
		# Ordinal order [cohort 1, ..., cohort G, never-treated]:
		probs_ord <- cbind(
			cumprobs[, 1, drop = FALSE],
			cumprobs[, -1, drop = FALSE] -
				cumprobs[, -ncol(cumprobs), drop = FALSE],
			1 - cumprobs[, ncol(cumprobs)]
		)
		# Rearrange to cohort-label order [cohort 0 (never-treated), 1, ..., G].
		R_local <- ncol(probs_ord) - 1L
		probs <- cbind(
			probs_ord[, R_local + 1L, drop = FALSE],
			probs_ord[, seq_len(R_local), drop = FALSE]
		)
		return(probs)
	}
	stop(sprintf(
		"Internal error: .compute_cohort_prob_matrix() called with assignment_coefs$type = '%s'",
		type
	))
}


#' Sample per-unit cohort assignments from the propensity-score model
#'
#' For each row of `X`, draw a categorical cohort label `W_i` from
#' `Categorical(p_i)` where `p_i` is the corresponding row of
#' `.compute_cohort_prob_matrix(X, assignment_coefs)`. Vectorized via
#' `rowSums(u >= cumprobs_mat)` so the inner loop is implicit (no
#' per-row `apply` / `sample.int` overhead).
#'
#' @param X Numeric matrix, `N x d`.
#' @param assignment_coefs Non-`NULL` assignment-coefs object.
#'
#' @return Integer vector of length `N`, values in `0..R`.
#'
#' @keywords internal
#' @noRd
.sample_cohort_assignments <- function(X, assignment_coefs) {
	probs <- .compute_cohort_prob_matrix(X, assignment_coefs)
	N <- nrow(probs)
	u <- stats::runif(N)
	cumprobs_mat <- t(apply(probs, 1, cumsum))
	assignments <- rowSums(u >= cumprobs_mat)
	# Cap at G defensively (in case of floating-point edge cases where
	# u_i == 1.0). Without this cap, an exact u_i == 1 would map to G + 1.
	assignments <- pmin(assignments, ncol(probs) - 1L)
	as.integer(assignments)
}


#' Monte Carlo estimate of `E[pi_g(X)]` for `g` in `0..R`
#'
#' Used by `getTes()` to compute the propensity-weighted population ATT
#' truth under non-marginal DGPs. Returns a length-`(G + 1)` numeric
#' vector summing to 1 (the marginal cohort probabilities under the
#' specified DGP and X distribution).
#'
#' @param assignment_coefs Non-`NULL` assignment-coefs object.
#' @param d Integer >= 1. Number of covariates (must match the
#'   dimension of `assignment_coefs$coefs`).
#' @param distribution Character. One of `"gaussian"` or `"uniform"`,
#'   matching `simulateData()`'s `distribution` argument.
#' @param M Integer. Number of Monte Carlo draws. Default 10000 gives
#'   ~0.5% standard error on each component.
#' @param seed Optional integer for reproducibility. Per the
#'   seed-offset convention in `.gen_assignment_coefs()`, this is
#'   typically `coefs_obj$seed + 2L`. `NA` (or `NULL`) means "draw from the
#'   ambient random-number generator" --- no `set.seed()` is called.
#'
#' @return Numeric vector of length `G + 1`, sums to 1.
#'
#' @keywords internal
#' @noRd
.expected_cohort_probs <- function(
	assignment_coefs,
	d,
	distribution = "gaussian",
	M = 10000L,
	seed = NULL
) {
	# Validate `distribution` BEFORE seeding: `.apply_seed()` mutates the ambient
	# RNG, so validating after it would advance the caller's stream on a bad
	# `distribution` + non-NULL `seed` before erroring.
	distribution <- match.arg(distribution, c("gaussian", "uniform"))
	.apply_seed(seed)
	X_mc <- if (distribution == "gaussian") {
		matrix(rnorm(M * d), nrow = M, ncol = d)
	} else {
		a <- sqrt(3)
		matrix(stats::runif(M * d, min = -a, max = a), nrow = M, ncol = d)
	}
	probs <- .compute_cohort_prob_matrix(X_mc, assignment_coefs)
	colMeans(probs)
}


#' Draw auxiliary cohort counts under the covariate-dependent DGP
#'
#' Under non-marginal `assignment_type`, `indep_counts` must come from the same
#' DGP as the main sample (drawing from the uniform multinomial would silently
#' break the asymptotic-exactness guarantee for `indep_counts`-using downstream
#' tests). Reuses `.retry_until_rank_ok()` and returns only the count vector.
#'
#' @param N,d,T,G,distribution,guarantee_rank_condition,assignment_coefs,max_iters
#'   As in `.retry_until_rank_ok()` (`T` is kept for `.drawCovariates()` parity).
#'
#' @return Integer vector of length `G + 1` of cohort counts, summing to N.
#' @keywords internal
#' @noRd
.draw_indep_assignments_covariate <- function(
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
	res <- .retry_until_rank_ok(
		N = N,
		d = d,
		T = T,
		G = G,
		distribution = distribution,
		guarantee_rank_condition = guarantee_rank_condition,
		assignment_coefs = assignment_coefs,
		max_iters = max_iters,
		label = "auxiliary "
	)
	as.integer(res$counts)
}


#' Retry per-unit (X, W) draws until the cohort-count rank condition holds
#'
#' Shared helper between `.generateBaseEffectsCovariate()` (main-sample path)
#' and `.draw_indep_assignments_covariate()` (auxiliary `indep_counts` path).
#' Loops until either (a) the drawn cohort counts satisfy the rank condition
#' (each cohort has >= 1 unit, and >= d + 1 if `guarantee_rank_condition`),
#' or (b) the retry budget `max_iters` is exhausted (then stop with a
#' user-actionable error).
#'
#' Each iteration draws a fresh (X, W) pair via `.drawCovariates()` +
#' `.sample_cohort_assignments()`. The RNG state advances per iteration ---
#' retries are deterministic given the initial seed but use fresh random
#' draws each time.
#'
#' @param N Integer. Number of units.
#' @param d Integer >= 1. Number of covariates.
#' @param T Integer. Number of time periods (for X_long expansion).
#' @param G Integer. Number of treated cohorts.
#' @param distribution Character. Covariate distribution.
#' @param guarantee_rank_condition Logical.
#' @param assignment_coefs Non-NULL assignment-coefs object.
#' @param max_iters Integer. Maximum retry attempts.
#' @param label Character. Inserted into the rank-condition-exhausted
#'   error message (empty string for the main sample, `"auxiliary "` for
#'   the indep_assignments path). Lets the same loop emit a contextually
#'   accurate message at each call site.
#'
#' @return List with `X` (N x d matrix), `X_long` (N*T x d matrix),
#'   `W` (length-N integer vector, values 0..R), and `counts` (length-(G+1)
#'   integer vector).
#' @keywords internal
#' @noRd
.retry_until_rank_ok <- function(
	N,
	d,
	T,
	G,
	distribution,
	guarantee_rank_condition,
	assignment_coefs,
	max_iters,
	label
) {
	attempt <- 0L
	repeat {
		attempt <- attempt + 1L
		cov <- .drawCovariates(
			N = N,
			d = d,
			T = T,
			distribution = distribution
		)
		W <- .sample_cohort_assignments(cov$X, assignment_coefs)
		counts <- tabulate(W + 1L, nbins = G + 1L)
		min_count <- min(counts)
		ok <- min_count >= 1L
		if (guarantee_rank_condition) {
			ok <- ok && (min_count >= d + 1L)
		}
		if (ok) {
			break
		}
		if (attempt >= max_iters) {
			if (guarantee_rank_condition) {
				bar_desc <- "the rank condition (min count >= d + 1)"
				suggestion <- paste0(
					"Try a larger N, a smaller assignment_strength, or set ",
					"guarantee_rank_condition = FALSE."
				)
			} else {
				bar_desc <- "a non-empty count in every cohort (min count >= 1)"
				suggestion <- "Try a larger N or a smaller assignment_strength."
			}
			msg <- sprintf(
				paste0(
					"Failed to draw %scohort assignments satisfying %s ",
					"after %d attempts at assignment_type = '%s', ",
					"assignment_strength = %g, N = %s, G = %s, d = %s. ",
					"Under covariate-dependent assignment with strong covariate-cohort ",
					"coupling, the smallest treated cohorts can have arbitrarily small ",
					"counts. %s"
				),
				label,
				bar_desc,
				max_iters,
				assignment_coefs$type,
				assignment_coefs$strength,
				N,
				G,
				d,
				suggestion
			)
			# Surface the effective (post-fallthrough) interaction_strength when
			# interactions are present so the user knows which knob to lower.
			if (!is.null(assignment_coefs$interaction_strength)) {
				msg <- paste0(
					msg,
					sprintf(
						" (effective assignment_interaction_strength = %g; consider lowering it or assignment_strength.)",
						assignment_coefs$interaction_strength
					)
				)
			}
			stop(msg, call. = FALSE)
		}
	}
	list(
		X = cov$X,
		X_long = cov$X_long,
		W = W,
		counts = counts
	)
}


#' Population covariate means of each cohort, `E[X_i | W_i = g]`
#'
#' @description
#' The covariates have mean 0, so all cohort means are 0 if assignment does not
#' depend on them. Otherwise computes `E[X pi_g(X)] / E[pi_g(X)]` on a fixed
#' lattice, without using the random number generator: the Kronecker sequence
#' generated by the square roots of the first `d` primes, and its mirror image.
#' @param G,d Integers; treated cohorts and covariates.
#' @param assignment_coefs Coefficients of the assignment model, or `NULL`.
#' @param distribution `"gaussian"` or `"uniform"`.
#' @param M Integer; lattice points before mirroring.
#' @return A `(G + 1)` x `d` matrix, never-treated units first.
#' @keywords internal
#' @noRd
.population_cohort_means <- function(
	G,
	d,
	assignment_coefs,
	distribution,
	M = 1e5L
) {
	if (is.null(assignment_coefs)) {
		return(matrix(0, nrow = G + 1L, ncol = d))
	}
	candidates <- seq_len(20L * d + 20L)[-1L]
	is_prime <- vapply(
		candidates,
		function(k) all(k %% seq_len(floor(sqrt(k)))[-1L] != 0),
		logical(1L)
	)
	primes <- candidates[is_prime][seq_len(d)]
	sqrt_primes <- sqrt(primes)
	num <- matrix(0, nrow = G + 1L, ncol = d)
	den <- numeric(G + 1L)
	chunk_size <- 10000L
	for (start in seq.int(1L, M, by = chunk_size)) {
		idx <- seq.int(start, min(start + chunk_size - 1L, M))
		U <- (outer(idx, sqrt_primes) + 0.5) %% 1
		X <- if (distribution == "gaussian") {
			stats::qnorm(U)
		} else {
			sqrt(3) * (2 * U - 1)
		}
		X <- rbind(X, -X)
		probs <- .compute_cohort_prob_matrix(X, assignment_coefs)
		num <- num + crossprod(probs, X)
		den <- den + colSums(probs)
	}
	num / den
}
