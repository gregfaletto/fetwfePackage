library(testthat)
library(fetwfe)

# .unpack_simulated_obj() must report non-FETWFE_simulated errors at the
# calling *WithSimulatedData() wrapper via sys.call(-1), not the helper.
test_that("*WithSimulatedData reject non-FETWFE_simulated at the caller, not the helper (#270)", {
	bad <- list(a = 1)
	chk <- function(e, wrapper_name) {
		expect_s3_class(e, "error")
		expect_match(
			conditionMessage(e),
			"must be an object of class 'FETWFE_simulated'",
			fixed = TRUE
		)
		expect_identical(as.character(conditionCall(e)[[1]]), wrapper_name)
	}
	chk(
		tryCatch(etwfeWithSimulatedData(bad), error = identity),
		"etwfeWithSimulatedData"
	)
	chk(
		tryCatch(twfeCovsWithSimulatedData(bad), error = identity),
		"twfeCovsWithSimulatedData"
	)
	chk(
		tryCatch(fetwfeWithSimulatedData(bad), error = identity),
		"fetwfeWithSimulatedData"
	)
	chk(
		tryCatch(betwfeWithSimulatedData(bad), error = identity),
		"betwfeWithSimulatedData"
	)
})
