#' Correlate expression and fitness
#'
#' Compute correlations between expression genes and fitness genes across
#' aligned cell lines. Previously computed BaCoN scores are cleared.
#'
#' @param object A `BufferingPrediction` object.
#' @param use Method for handling missing observations, passed to [stats::cor()].
#' @param method Correlation method, passed to [stats::cor()].
#' @return An updated `BufferingPrediction` object.
#' @export
methods::setGeneric("correlate", function(object, use = "pairwise.complete.obs",
                                          method = "pearson") {
  methods::standardGeneric("correlate")
})

#' @rdname correlate
#' @export
methods::setMethod("correlate", "BufferingPrediction",
                   function(object, use = "pairwise.complete.obs", method = "pearson") {
  object@correlations <- stats::cor(expression_matrix(object), fitness(object),
                                    use = use, method = method)
  object@bacon_scores <- NULL
  object
})
