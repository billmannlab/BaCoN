test_that("dependent cell lines are removed while matrix names are preserved", {
  x <- rbind(a = c(1, 2, 3, 4), b = c(2, 4, 6, 8), c = c(1, 4, 2, 3))
  colnames(x) <- paste0("gene", 1:4)

  result <- remove_dependent_cell_lines(x, verbose = FALSE)

  expect_equal(nrow(result), 2)
  expect_identical(colnames(result), colnames(x))
  expect_identical(result, x[rownames(result), , drop = FALSE])
  expect_gt(min(eigen(stats::cov(t(result)), symmetric = TRUE)$values), 0)
})

test_that("invalid cell lines are removed and reported", {
  x <- rbind(
    valid = c(1, 2, 3, 4),
    constant = c(1, 1, 1, 1),
    missing = c(1, NA, 3, 4)
  )

  expect_output(result <- remove_dependent_cell_lines(x), "non-finite values")
  expect_identical(result, x["valid", , drop = FALSE])
  expect_silent(remove_dependent_cell_lines(x, verbose = FALSE))
})

test_that("cell lines must not outnumber genes", {
  expect_error(
    remove_dependent_cell_lines(matrix(1, 3, 2)),
    "at least as many columns as rows"
  )
})
