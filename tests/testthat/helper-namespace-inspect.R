# Package-agnostic AST/namespace primitives for source-shape guardrails.
# Inspects the package namespace (not `R/*.R` text) so guardrails run under both
# `load_all()` and `R CMD check`. Sourced automatically by testthat before
# `test-*.R`; `.ns_` prefix avoids colliding with fixture helpers.

# Name-sorted named list of all function objects in `pkg`'s namespace (drops
# non-functions like environments and constants).
.ns_functions <- function(pkg = "fetwfe") {
	ns <- asNamespace(pkg)
	nms <- sort(ls(ns, all.names = TRUE))
	objs <- mget(nms, envir = ns, inherits = FALSE)
	objs[vapply(objs, is.function, logical(1))]
}

# Function body plus non-empty formal defaults (formal defaults can hold
# arbitrary R code invisible to `body()`). Literal `NULL` defaults are dropped
# because `out[[length(out) + 1L]] <- NULL` is a no-op (pinned in
# `test-namespace-inspect-463.R`).
.ns_code_exprs <- function(f) {
	out <- list()
	fn_body <- body(f)
	if (!is.null(fn_body)) {
		out[[length(out) + 1L]] <- fn_body
	}
	fmls <- formals(f)
	for (i in seq_along(fmls)) {
		if (identical(fmls[[i]], quote(expr = ))) {
			next
		}
		out[[length(out) + 1L]] <- fmls[[i]]
	}
	out
}

# Deparsed body and formal defaults for each namespace function (`control`
# pinned for determinism; deparsing expressions rather than function objects
# drops comments).
.ns_deparsed_code <- function(pkg = "fetwfe") {
	lapply(.ns_functions(pkg), function(f) {
		exprs <- .ns_code_exprs(f)
		if (length(exprs) == 0L) {
			return(character(0))
		}
		unlist(lapply(
			exprs,
			deparse,
			control = c("keepInteger", "keepNA")
		))
	})
}

# Depth-first AST walk calling `visit(node, ancestors)` with `ancestors`
# outermost-first (excluding `node`). Tests `kids[[i]]` inline because binding
# R's empty symbol (e.g. `x[, 1]` or a no-default formal) triggers a missing-arg
# error on use.
.ns_walk_ast <- function(expr, visit, ancestors = list()) {
	visit(expr, ancestors)
	if (is.call(expr) || is.pairlist(expr) || is.expression(expr)) {
		kids <- as.list(expr)
		inner <- c(ancestors, list(expr))
		for (i in seq_along(kids)) {
			if (identical(kids[[i]], quote(expr = ))) {
				next
			}
			.ns_walk_ast(kids[[i]], visit, inner)
		}
	}
	invisible(NULL)
}

# TRUE if any symbol in `syms` appears in the subtree rooted at `expr`.
.ns_subtree_has_symbol <- function(expr, syms) {
	found <- FALSE
	.ns_walk_ast(expr, function(node, ancestors) {
		if (!found && is.symbol(node) && as.character(node) %in% syms) {
			found <<- TRUE
		}
	})
	found
}

# Function name invoked by `expr`, unwrapping `::` / `:::` (e.g.
# `Matrix::crossprod(...)` whose head is a call, not a symbol), or
# `NA_character_` for non-calls or non-symbol heads (`f()()`, `x$m()`, closures).
.ns_callee_name <- function(expr) {
	if (!is.call(expr)) {
		return(NA_character_)
	}
	# Call element 1 is never the empty symbol; avoid shadowing `utils::head()`.
	fn_head <- expr[[1]]
	if (
		is.call(fn_head) &&
			length(fn_head) == 3L &&
			is.symbol(fn_head[[1]]) &&
			as.character(fn_head[[1]]) %in% c("::", ":::")
	) {
		fn_head <- fn_head[[3]]
	}
	if (!is.symbol(fn_head)) {
		return(NA_character_)
	}
	as.character(fn_head)
}

# TRUE if `expr` is a call to any function name in `fn` (`::`/`:::` unwrapped).
.ns_is_call_to <- function(expr, fn) {
	nm <- .ns_callee_name(expr)
	!is.na(nm) && nm %in% fn
}

# The method registered for a generic defined in `generic_ns`, or NULL. Reads
# the S3 methods table: a lookup by name (`getS3method()`) also finds an
# unregistered method, because test code runs inside the package namespace.
.ns_registered_method <- function(method, generic_ns) {
	get(".__S3MethodsTable__.", envir = asNamespace(generic_ns))[[method]]
}
