#' @rdname BaCoN
#' @export
methods::setMethod(
  "BaCoN",
  "BufferingPrediction",
  function(
    input_matrix,
    cf = 0.05,
    verbose = TRUE
  ) {
    if (is.null(input_matrix@correlations)) {
      stop("Correlations have not been computed; call correlate() first.")
    }

    input_matrix@bacon_scores <- BaCoN(
      input_matrix@correlations,
      cf = cf,
      verbose = verbose
    )
    input_matrix
  }
)
