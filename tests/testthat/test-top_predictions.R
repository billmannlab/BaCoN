make_top_prediction <- function() {
  expression <- matrix(c(1, 2, 3, 4, 1, 2, 3, 4, 1, 4, 2, 3), 4,
                       dimnames = list(paste0("cell", 1:4), c("A", "B", "C")))
  object <- BufferingPrediction(expression, expression)
  object@bacon_scores <- matrix(0, 3, 3, dimnames = list(colnames(expression), colnames(expression)))
  object@bacon_scores[c("A", "B"), "C"] <- c(0.9, 0.8)
  object@correlations <- object@bacon_scores
  object
}

test_that("top predictions rank pairs without annotations", {
  object <- make_top_prediction()
  result <- top_predictions(object)
  expect_identical(result$expression_gene, c("A", "B"))
  expect_identical(result$rank, 1:2)
  expect_identical(names(result), c("expression_gene", "fitness_gene", "score", "correlation", "rank"))
  expect_equal(nrow(top_predictions(object, pairs = 1)), 1)
})

test_that("predictions can be annotated with cumulative FDR", {
  object <- make_top_prediction()
  predictions <- top_predictions(object)
  result <- annotate_predictions(object, predictions, true_positive_pairs = list(paralog = "A;C"),
                                 proximity_pairs = "B;C", coex_z_score = 0)
  expect_identical(result$sorted_pair, c("A;C", "B;C"))
  expect_identical(result$paralog, c(TRUE, FALSE))
  expect_identical(result$proximity, c(FALSE, TRUE))
  expect_identical(result$coexpressed, c(FALSE, TRUE))
  expect_equal(result$FDR, c(0, 0.5))
  expect_false("FDR" %in% names(annotate_predictions(object, predictions,
                                                      true_positive_pairs = list(paralog = "A;C"), proximity_pairs = "B;C",
                                                      include_FDR = FALSE)))
  expect_error(annotate_predictions(object, predictions, NULL, character()), "Provide reference")
})

test_that("reference sets protect overlapping false positives and self-pairs", {
  object <- make_top_prediction()
  predictions <- data.frame(expression_gene = c("A", "B", "C"),
                            fitness_gene = c("C", "C", "C"))
  result <- annotate_predictions(object, predictions,
                                 true_positive_pairs = list(ensembl = "A;C", ito = "B;C"),
                                 proximity_pairs = c("A;C", "C;C"), coex_z_score = 0)
  expect_identical(result$ensembl, c(TRUE, FALSE, FALSE))
  expect_identical(result$ito, c(FALSE, TRUE, FALSE))
  expect_identical(result$true_positive, c(TRUE, TRUE, TRUE))
  expect_identical(result$protected, c(TRUE, TRUE, TRUE))
  expect_equal(result$FDR, c(0, 0, 0))

  alternative <- annotate_predictions(object, predictions,
                                      true_positive_pairs = list(ensembl = "A;C"),
                                      proximity_pairs = c("A;C", "B;C", "C;C"),
                                      count_self_pairs_as_true_positive = FALSE,
                                      coex_z_score = 0)
  expect_identical(alternative$true_positive, c(TRUE, FALSE, FALSE))
  expect_identical(alternative$protected, c(TRUE, FALSE, TRUE))
  expect_equal(alternative$FDR, c(0, 0.5, 0.5))

  unprotected <- annotate_predictions(object, predictions,
                                      true_positive_pairs = list(ensembl = "A;C"),
                                      protected_pairs = list(), proximity_pairs = "C;C",
                                      protect_self_pairs = FALSE, coex_z_score = 0)
  expect_identical(unprotected$protected, c(FALSE, FALSE, FALSE))
})

test_that("top predictions require BaCoN scores", {
  object <- make_top_prediction()
  object@bacon_scores <- NULL
  expect_error(top_predictions(object), "BaCoN scores have not been computed")
})

test_that("true-positive set names do not overwrite prediction columns", {
  object <- make_top_prediction()
  predictions <- top_predictions(object)
  expect_error(annotate_predictions(object, predictions, list("A;C"), character()), "unique, non-empty names")
  expect_error(annotate_predictions(object, predictions, list(a = "A;C", a = "B;C"), character()),
               "unique, non-empty names")
  expect_error(annotate_predictions(object, predictions, list(proximity = "A;C"), character()),
               "must not conflict")
  expect_error(annotate_predictions(object, predictions, list(score = "A;C"), character()),
               "must not conflict")
  expect_s3_class(annotate_predictions(object, predictions, list(), character()), "data.frame")
})
