test_that("BaCoN sanity check accepts calculated scores", {
  correlations <- matrix(c(0.2, -0.5, 0.8, 0.1, NA, -0.3), nrow = 2,
                         dimnames = list(c("a", "b"), c("c", "d", "e")))
  scores <- BaCoN(correlations, verbose = FALSE)

  set.seed(42)
  expect_true(BaCoN_sanity_check(correlations, scores, n = 2))
})

test_that("BaCoN sanity check warns when no comparisons are available", {
  correlations <- matrix(NA_real_, nrow = 1, ncol = 1,
                         dimnames = list("a", "b"))
  expect_warning(
    expect_true(BaCoN_sanity_check(correlations, correlations, n = 1)),
    "No non-missing comparisons are available"
  )
})
