test_that("gene pairs are sorted consistently", {
  expect_identical(sort_gene_pairs(c("B", "A"), c("A", "C")), c("A;B", "A;C"))
  expect_identical(sort_gene_pairs(pairs = c("B;A", "C;A")), c("A;B", "A;C"))
  expect_identical(sort_gene_pairs("A", "B", invert = TRUE), "B;A")
})
