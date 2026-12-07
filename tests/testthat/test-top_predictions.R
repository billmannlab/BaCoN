make_top_prediction <- function() {
  expression <- matrix(c(1, 2, 3, 4, 1, 2, 3, 4, 1, 4, 2, 3), 4,
                       dimnames = list(paste0("cell", 1:4), c("A", "B", "C")))
  object <- BufferingPrediction(expression, expression)
  object@bacon_scores <- matrix(0, 3, 3, dimnames = list(colnames(expression), colnames(expression)))
  object@bacon_scores[c("A", "B"), "C"] <- c(0.9, 0.8)
  object@correlations <- object@bacon_scores
  object
}

test_that("top predictions rank and annotate pairs with cumulative FDR", {
  object <- make_top_prediction()
  result <- top_predictions(object, paralog_pairs = "A;C", proximity_pairs = "B;C",
                            coex_z_score = 0)
  expect_identical(result$expression_gene, c("A", "B"))
  expect_identical(result$rank, 1:2)
  expect_identical(result$sorted_pair, c("A;C", "B;C"))
  expect_identical(result$paralog, c(TRUE, FALSE))
  expect_identical(result$proximity, c(FALSE, TRUE))
  expect_identical(result$coexpressed, c(FALSE, TRUE))
  expect_equal(result$FDR, c(0, 0.5))
  expect_equal(nrow(top_predictions(object, pairs = 1, paralog_pairs = "A;C",
                                   proximity_pairs = "B;C")), 1)
  expect_false("FDR" %in% names(top_predictions(object, paralog_pairs = "A;C",
                                                proximity_pairs = "B;C", include_FDR = FALSE)))
})

test_that("top predictions require BaCoN scores", {
  object <- make_top_prediction()
  object@bacon_scores <- NULL
  expect_error(top_predictions(object, paralog_pairs = character(), proximity_pairs = character()),
               "BaCoN scores have not been computed")
})
