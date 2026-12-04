# This file is part of the standard setup for testthat.
# It is recommended that you do not modify it.
#
# Where should you do additional test configuration?
# Learn more about the roles of various files in:
# * https://r-pkgs.org/testing-design.html#sec-tests-files-overview
# * https://testthat.r-lib.org/articles/special-files.html

library(testthat)
library(fetwfe)

# Keep CRAN checks single-process so multi-threaded BLAS/solvers inside parallel
# workers cannot exceed CRAN's 2-core CPU/elapsed threshold. Local devtools and
# CI set NOT_CRAN=true and still run in parallel.
if (
	!identical(Sys.getenv("NOT_CRAN"), "true") &&
		!nzchar(Sys.getenv("TESTTHAT_PARALLEL"))
) {
	Sys.setenv(TESTTHAT_PARALLEL = "false")
}

test_check("fetwfe")
