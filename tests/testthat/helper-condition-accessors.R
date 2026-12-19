# Degrading accessors for tryCatch()-captured conditions. Unlike
# expect_error() + conditionMessage(NULL), a non-erroring call degrades to a
# readable sentinel instead of aborting a test loop and hiding later cells.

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
