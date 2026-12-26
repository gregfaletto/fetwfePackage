# Evaluates `code` with requireNamespace() reporting `pkg` as not installed.
with_missing_package <- function(pkg, code) {
	rn <- base::requireNamespace
	testthat::with_mocked_bindings(
		code,
		requireNamespace = function(package, ...) {
			if (identical(package, pkg)) FALSE else rn(package, ...)
		},
		.package = "base"
	)
}
