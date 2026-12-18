library(testthat)
library(fetwfe)

# Unit tests for the namespace-inspection primitives in `helper-namespace-inspect.R`.
# Uses `str2lang()` where expressions define functions or hold empty symbols so
# `keep.source` cannot affect AST shape. Package-level primitives are tested on
# drift-free namespace properties (plus two stable name probes) rather than counts.

.nsi_visited <- function(expr) {
	seen <- list()
	.ns_walk_ast(expr, function(node, ancestors) {
		seen[[length(seen) + 1L]] <<- list(node = node, ancestors = ancestors)
	})
	seen
}

.nsi_saw <- function(visited, target) {
	any(vapply(visited, function(v) identical(v$node, target), logical(1)))
}

# --- .ns_walk_ast -------------------------------------------------------------

test_that(".ns_walk_ast visits every node of a known expression", {
	# Exact node count (7) catches a walker that stops recursing into nested calls.
	visited <- .nsi_visited(quote(a + b * c))
	expect_identical(length(visited), 7L)
	for (node in list(
		quote(a + b * c),
		as.symbol("+"),
		quote(a),
		quote(b * c),
		as.symbol("*"),
		quote(b),
		quote(c)
	)) {
		expect_true(.nsi_saw(visited, node))
	}

	leaf <- .nsi_visited(quote(x))
	expect_identical(length(leaf), 1L)
	expect_identical(leaf[[1]]$node, quote(x))
	expect_identical(leaf[[1]]$ancestors, list())
})

test_that(".ns_walk_ast passes ancestors outermost-first", {
	# `test-cluster_floor.R` relies on outermost-first ancestor order.
	visited <- .nsi_visited(quote(a + b * c))
	deepest <- Filter(function(v) identical(v$node, quote(c)), visited)
	expect_identical(length(deepest), 1L)
	anc <- deepest[[1]]$ancestors
	expect_identical(length(anc), 2L)
	expect_identical(anc[[1]], quote(a + b * c))
	expect_identical(anc[[2]], quote(b * c))
	expect_false(identical(anc[[length(anc)]], quote(c)))
})

test_that(".ns_walk_ast does not choke on R's empty symbol", {
	# Where an empty symbol has a following sibling, verify the walk reaches it
	# (all-empty formals only check the pairlist itself is visited).
	idx <- .nsi_visited(str2lang("x[, 1]"))
	expect_identical(length(idx), 4L)
	expect_true(.nsi_saw(idx, quote(x)))
	expect_true(.nsi_saw(idx, 1))

	fmls <- .nsi_visited(formals(function(a, b = 2) NULL))
	expect_identical(length(fmls), 2L)
	expect_true(.nsi_saw(fmls, 2))
	expect_identical(length(.nsi_visited(formals(function(a, b) NULL))), 1L)

	# Nested `function` call has 4 elements (head, formals, body, srcref) -> 9 nodes.
	nested <- .nsi_visited(str2lang("function(a, b = 2) a + b"))
	expect_identical(length(nested), 9L)
	expect_true(.nsi_saw(nested, quote(a + b)))
	expect_true(.nsi_saw(nested, 2))

	expect_identical(
		length(.nsi_visited(parse(text = "a; b", keep.source = FALSE))),
		3L
	)
})

# --- .ns_code_exprs -----------------------------------------------------------

test_that(".ns_code_exprs returns the body and every code-carrying default", {
	f <- function(x, y = 1 + 2, z) {
		x + 1
	}
	exprs <- .ns_code_exprs(f)
	expect_identical(length(exprs), 2L)
	expect_identical(exprs[[1]], body(f))
	expect_identical(exprs[[2]], quote(1 + 2))
})

test_that(".ns_code_exprs sees code that body() alone cannot", {
	# `S` appears only in the formal default, invisible to `body()`.
	g <- function(x, S, v = max(as.numeric(t(x) %*% S %*% x), 0)) {
		v
	}
	expect_false(.ns_subtree_has_symbol(body(g), "S"))
	expect_true(any(vapply(
		.ns_code_exprs(g),
		function(e) .ns_subtree_has_symbol(e, "S"),
		logical(1)
	)))
})

test_that(".ns_code_exprs handles a NULL body and a primitive", {
	expect_identical(length(.ns_code_exprs(function(a) NULL)), 0L)
	expect_identical(length(.ns_code_exprs(sum)), 0L)
	expect_identical(length(.ns_code_exprs(length)), 0L)

	# Literal `NULL` defaults are dropped (see `.ns_code_exprs()`).
	dropped <- .ns_code_exprs(function(a, b = NULL, c = 1 + 2) NULL)
	expect_identical(length(dropped), 1L)
	expect_identical(dropped[[1]], quote(1 + 2))
})

# --- .ns_is_call_to -----------------------------------------------------------

test_that(".ns_is_call_to matches bare and namespace-qualified heads", {
	expect_true(.ns_is_call_to(quote(foo(1)), "foo"))
	# `Matrix::crossprod(x)` has a `::` call as its head, not a symbol.
	expect_true(.ns_is_call_to(str2lang("Matrix::crossprod(x)"), "crossprod"))
	expect_true(.ns_is_call_to(
		str2lang("fetwfe:::.floor_cluster_quad(q, 'site')"),
		".floor_cluster_quad"
	))
	expect_true(.ns_is_call_to(quote(a %*% b), c("%*%", "crossprod")))
	expect_true(.ns_is_call_to(quote(crossprod(a, b)), c("%*%", "crossprod")))
})

test_that(".ns_is_call_to declines a non-call and a different function", {
	expect_false(.ns_is_call_to(quote(x), "x"))
	expect_false(.ns_is_call_to(42, "foo"))
	expect_false(.ns_is_call_to("foo", "foo"))
	expect_false(.ns_is_call_to(quote(foo(1)), "bar"))
	# Package name must not match; only the function name matches.
	expect_false(.ns_is_call_to(str2lang("Matrix::crossprod(x)"), "Matrix"))
})

# --- .ns_subtree_has_symbol ---------------------------------------------------

test_that(".ns_subtree_has_symbol finds a symbol at any depth", {
	expect_true(.ns_subtree_has_symbol(
		str2lang("f(g(h(i(target))))"),
		"target"
	))
	expect_true(.ns_subtree_has_symbol(quote(a + b), c("z", "b")))
	expect_true(.ns_subtree_has_symbol(quote(foo(1)), "foo"))
	expect_true(.ns_subtree_has_symbol(
		str2lang("function(a = target) NULL"),
		"target"
	))
	expect_true(.ns_subtree_has_symbol(str2lang("x[, target]"), "target"))
})

test_that(".ns_subtree_has_symbol returns FALSE when the symbol is absent", {
	expect_false(.ns_subtree_has_symbol(
		str2lang("f(g(h(i(target))))"),
		"absent_symbol"
	))
	expect_false(.ns_subtree_has_symbol(quote(a + b), character(0)))
	expect_false(.ns_subtree_has_symbol(quote(f("target")), "target"))
})

# --- .ns_deparsed_code --------------------------------------------------------

test_that(".ns_deparsed_code's deparse contract drops comments and srcrefs", {
	old <- options(keep.source = TRUE)
	on.exit(options(old), add = TRUE)
	# Confirm fixture carries a srcref and comment before checking removal.
	f <- eval(parse(
		text = "function(a = 1) {\n\t# NSI_COMMENT_MARKER\n\ta + 1\n}",
		keep.source = TRUE
	))
	expect_false(is.null(attr(body(f), "srcref")))
	expect_true(any(grepl(
		"NSI_COMMENT_MARKER",
		deparse(f, control = c("keepInteger", "keepNA", "useSource")),
		fixed = TRUE
	)))

	txt <- unlist(lapply(
		.ns_code_exprs(f),
		deparse,
		control = c("keepInteger", "keepNA")
	))
	expect_false(any(grepl("NSI_COMMENT_MARKER", txt, fixed = TRUE)))
	expect_false(any(grepl("srcref", txt, fixed = TRUE)))
	# Default renders as its own element (`grepl("1", txt)` would match `a + 1`).
	expect_true("1" %in% txt)
})

test_that(".ns_deparsed_code covers bodies and defaults for the namespace", {
	fns <- .ns_functions("fetwfe")
	code <- .ns_deparsed_code("fetwfe")
	expect_identical(names(code), names(fns))
	expect_true(all(vapply(code, is.character, logical(1))))
	expect_false(any(vapply(
		code,
		function(x) any(grepl("srcref", x, fixed = TRUE)),
		logical(1)
	)))

	# Every non-empty, non-NULL default adds deparsed lines beyond `body()` alone.
	has_code_default <- vapply(
		fns,
		function(f) {
			fmls <- formals(f)
			if (length(fmls) == 0L) {
				return(FALSE)
			}
			any(vapply(
				seq_along(fmls),
				function(i) {
					!identical(fmls[[i]], quote(expr = )) && !is.null(fmls[[i]])
				},
				logical(1)
			))
		},
		logical(1)
	)
	expect_true(any(has_code_default))
	body_lines <- vapply(
		names(fns),
		function(nm) {
			b <- body(fns[[nm]])
			if (is.null(b)) {
				0L
			} else {
				length(deparse(b, control = c("keepInteger", "keepNA")))
			}
		},
		integer(1)
	)
	code_lines <- vapply(code, length, integer(1))
	expect_true(all(
		code_lines[has_code_default] > body_lines[has_code_default]
	))
})

test_that(".ns_deparsed_code does not depend on the keep.source option", {
	old <- options(keep.source = TRUE)
	on.exit(options(old), add = TRUE)
	kept <- .ns_deparsed_code("fetwfe")
	options(keep.source = FALSE)
	dropped <- .ns_deparsed_code("fetwfe")
	expect_identical(kept, dropped)

	# Pin body-then-defaults order without calling `.ns_code_exprs()`.
	ctrl <- c("keepInteger", "keepNA")
	fml <- formals(fetwfe:::.floor_cluster_quad)
	expect_identical(
		kept[[".floor_cluster_quad"]],
		c(
			deparse(body(fetwfe:::.floor_cluster_quad), control = ctrl),
			deparse(fml$err_threshold, control = ctrl),
			deparse(fml$warn_threshold, control = ctrl)
		)
	)
	# `keepInteger` renders integer literals as `1L`.
	expect_true(any(grepl("1L", kept[[".floor_cluster_quad"]], fixed = TRUE)))
})

# --- .ns_functions ------------------------------------------------------------

test_that(".ns_functions returns only functions, name-sorted", {
	fns <- .ns_functions()
	expect_true(length(fns) > 0L)
	expect_true(all(vapply(fns, is.function, logical(1))))
	expect_identical(names(fns), sort(names(fns)))
	expect_identical(fns, .ns_functions("fetwfe"))

	ns <- asNamespace("fetwfe")
	# `.packageName` is a non-function constant in package namespaces.
	expect_true(".packageName" %in% ls(ns, all.names = TRUE))
	expect_false(".packageName" %in% names(fns))
})

test_that(".ns_functions sees dot-prefixed internals, not just exports", {
	# `all.names = TRUE` is required so dot-prefixed internals are included.
	fns <- .ns_functions("fetwfe")
	expect_true(".floor_cluster_quad" %in% names(fns))
	expect_true("fetwfe" %in% names(fns))
	expect_identical(
		fns[[".floor_cluster_quad"]],
		fetwfe:::.floor_cluster_quad
	)
})
