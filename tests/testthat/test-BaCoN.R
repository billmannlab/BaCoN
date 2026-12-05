test_that("BaCoN scores rectangular matrices with missing values", {
  correlations <- matrix(c(0.2, -0.5, 0.8, 0.1, NA, -0.3), nrow = 2,
                         dimnames = list(c("a", "b"), c("c", "d", "e")))
  scores <- BaCoN(correlations, verbose = FALSE)

  expect_identical(dim(scores), dim(correlations))
  expect_identical(dimnames(scores), dimnames(correlations))
  expect_identical(attr(scores, "BaCoN_attributes")$y, 5L)
  expect_true(is.na(scores["a", "e"]))

  for (i in seq_len(nrow(correlations))) {
    for (j in seq_len(ncol(correlations))) {
      value <- correlations[i, j]
      if (is.na(value)) next
      count <- if (value >= 0) {
        sum(correlations[i, ] > value - 0.05, na.rm = TRUE) +
          sum(correlations[, j] > value - 0.05, na.rm = TRUE)
      } else {
        sum(correlations[i, ] < value + 0.05, na.rm = TRUE) +
          sum(correlations[, j] < value + 0.05, na.rm = TRUE)
      }
      expected <- if (value >= 0) 1 - count / 5 else -1 + count / 5
      expect_equal(unname(scores[i, j]), expected)
    }
  }
})

test_that("fast and slow BaCoN agree on ties and missing values", {
  correlations <- matrix(c(0, 0.2, -0.5, NA, 0.2, -0.5,
                           0.8, -0.1, NA, 0, 0.2, -0.5), nrow = 3,
                         dimnames = list(letters[1:3], letters[4:7]))

  for (cf in c(0, 0.05, 0.2)) {
    fast <- BaCoN(correlations, cf = cf, verbose = FALSE)
    slow <- BaCoN_slow(correlations, cf = cf, verbose = FALSE)

    expect_equal(fast, slow)
    expect_identical(dimnames(fast), dimnames(correlations))
    expect_identical(attr(fast, "BaCoN_attributes"), list(y = 7L))
  }
})
