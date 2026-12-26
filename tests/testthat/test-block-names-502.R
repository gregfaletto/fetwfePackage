# testthat's per-block results key on file and block name, so a repeated name
# merges two blocks' results and loses expectations (#502). Only literal names
# of top-level blocks are checked.
test_that("no test file repeats a test_that() block name (#502)", {
	files <- list.files(test_path(), "^test.*\\.[Rr]$", full.names = TRUE)
	expect_gt(length(files), 0)
	for (file in files) {
		block_names <- unlist(lapply(
			parse(file, keep.source = FALSE),
			function(e) {
				if (
					is.call(e) &&
						identical(e[[1]], quote(test_that)) &&
						is.character(e[[2]])
				) {
					e[[2]]
				}
			}
		))
		expect_identical(
			as.character(block_names[duplicated(block_names)]),
			character(0),
			label = paste("repeated block names in", basename(file))
		)
	}
})
