# Shared panel-data fixtures sourced automatically by testthat.

# Balanced panel (defaults keep N * (T - 1) > p with two covariates).
generate_panel_data <- function(N = 30, T = 10, R = 9, seed = 123) {
	set.seed(seed)
	stopifnot(R <= T - 1)
	unit_ids <- sprintf("unit%02d", 1:N)
	time_vals <- 1:T

	first_treat <- sapply(unit_ids, function(u) {
		if (runif(1) < 0.5) {
			Inf
		} else {
			if (R > 1) {
				sample(2:(R + 1), 1)
			} else {
				2
			}
		}
	})

	df <- do.call(
		rbind,
		lapply(seq_along(unit_ids), function(i) {
			unit <- unit_ids[i]
			ft <- first_treat[i]
			data.frame(
				time = as.integer(time_vals),
				unit = as.character(unit),
				treatment = as.integer(ifelse(time_vals >= ft, 1, 0)),
				cov1 = rnorm(T),
				cov2 = runif(T),
				y = rnorm(T)
			)
		})
	)

	df <- df[!(df$time == 1 & df$treatment == 1), ]

	df <- df[order(df$unit, df$time), ]
	rownames(df) <- NULL
	return(df)
}

# Panel with no never-treated units for allow_no_never_treated tests.
generate_bad_panel_data <- function(N = 30, T = 10, seed = 123) {
	set.seed(seed)
	unit_ids <- sprintf("unit%02d", 1:N)
	time_vals <- 1:T

	first_treat <- sapply(unit_ids, function(u) {
		sample(2:T, 1)
	})

	df <- do.call(
		rbind,
		lapply(seq_along(unit_ids), function(i) {
			unit <- unit_ids[i]
			ft <- first_treat[i]
			data.frame(
				time = as.integer(time_vals),
				unit = as.character(unit),
				treatment = as.integer(ifelse(time_vals >= ft, 1, 0)),
				cov1 = rnorm(T),
				cov2 = runif(T),
				y = rnorm(T)
			)
		})
	)

	df <- df[order(df$unit, df$time), ]
	rownames(df) <- NULL
	return(df)
}

# Minimal N = 3, T = 3 panel (never-treated, t = 2, t = 3).
# Draw cov1 before y when include_cov1 = TRUE to preserve fixed-seed outputs.
generate_minimal_panel_data <- function(seed = 123, include_cov1 = TRUE) {
	set.seed(seed)

	N <- 3
	T <- 3
	unit_ids <- sprintf("unit%02d", 1:N)
	time_vals <- 1:T

	first_treat <- sapply(unit_ids, function(u) {
		if (u == "unit01") {
			Inf
		} else if (u == "unit02") {
			2
		} else {
			3
		}
	})

	df <- do.call(
		rbind,
		lapply(seq_along(unit_ids), function(i) {
			unit <- unit_ids[i]
			ft <- first_treat[i]
			base <- data.frame(
				time = as.integer(time_vals),
				unit = as.character(unit),
				treatment = as.integer(ifelse(time_vals >= ft, 1, 0))
			)
			if (include_cov1) {
				base$cov1 <- rnorm(T)
			}
			base$y <- rnorm(T)
			base
		})
	)

	df <- df[!(df$time == 1 & df$treatment == 1), ]

	df <- df[order(df$unit, df$time), ]
	rownames(df) <- NULL
	return(df)
}
