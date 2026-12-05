# Degrading accessors for condition objects captured with tryCatch().
#
# WHY THESE EXIST, rather than expect_error()-and-reuse. A cell whose mutation
# makes the call SUCCEED has to fail its loop cleanly rather than abort it.
# expect_error() on a non-erroring call records its failure and returns NULL,
# and conditionMessage(NULL) aborts the block, skipping later cells and hiding
# the lost checks behind the block failure.
#
# These two degrade to a readable value instead of raising, so every assertion
# in a loop still runs and a red cell names itself.
#
# testthat sources helper-*.R before the tests.

msg_of <- function(x) {
	if (inherits(x, "condition")) {
		conditionMessage(x)
	} else {
		paste0("<no error; returned ", class(x)[1], ">")
	}
}

call_of <- function(x) {
	if (inherits(x, "condition")) {
		conditionCall(x)
	} else {
		quote(NO_ERROR_RAISED)
	}
}
