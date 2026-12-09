#' Correlate expression and fitness
#'
#' Compute correlations between expression genes and fitness genes across
#' aligned cell lines. Previously computed BaCoN scores are cleared.
#'
#' @param object A `BufferingPrediction` object.
#' @param use Method for handling missing observations, passed to
#'   [stats::cor()].
#' @param method Correlation method, passed to [stats::cor()].
#' @return An updated `BufferingPrediction` object.
#' @examples
#' cells <- paste0("cell", 1:4)
#' genes <- c("gene1", "gene2")
#' expression <- matrix(c(1, 2, 3, 4, 2, 4, 1, 3), 4,
#'   dimnames = list(cells, genes))
#' fitness <- matrix(c(4, 3, 2, 1, 1, 3, 4, 2), 4,
#'   dimnames = list(cells, genes))
#' object <- BufferingPrediction(expression, fitness)
#' object <- correlate(object)
#' correlations(object)
#' @export
methods::setGeneric(
  "correlate",
  function(object, use = "pairwise.complete.obs", method = "pearson") {
    methods::standardGeneric("correlate")
  }
)

#' @rdname correlate
#' @export
methods::setMethod(
  "correlate",
  "BufferingPrediction",
  function(object, use = "pairwise.complete.obs", method = "pearson") {
    object@correlations <- stats::cor(
      expression_matrix(object),
      fitness(object),
      use = use,
      method = method
    )
    object@bacon_scores <- NULL
    object
  }
)
