#' Access buffering prediction data and results
#'
#' @param object A `BufferingPrediction` object.
#' @return The requested matrix, or `NULL` for results not yet computed.
#' @export
methods::setGeneric("expression_matrix", function(object) {
  methods::standardGeneric("expression_matrix")
})

#' @rdname expression_matrix
#' @export
methods::setMethod(
  "expression_matrix",
  "BufferingPrediction",
  function(object) t(SummarizedExperiment::assay(object@expression))
)

#' @rdname expression_matrix
#' @export
methods::setGeneric("fitness", function(object) {
  methods::standardGeneric("fitness")
})

#' @rdname expression_matrix
#' @export
methods::setMethod("fitness", "BufferingPrediction", function(object) {
  t(SummarizedExperiment::assay(object@fitness))
})

#' @rdname expression_matrix
#' @export
methods::setGeneric("correlations", function(object) {
  methods::standardGeneric("correlations")
})

#' @rdname expression_matrix
#' @export
methods::setMethod("correlations", "BufferingPrediction", function(object) {
  object@correlations
})

#' @rdname expression_matrix
#' @export
methods::setGeneric("bacon_scores", function(object) {
  methods::standardGeneric("bacon_scores")
})

#' @rdname expression_matrix
#' @export
methods::setMethod("bacon_scores", "BufferingPrediction", function(object) {
  object@bacon_scores
})
