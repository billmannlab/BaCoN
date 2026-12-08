#' Calculate BaCoN scores
#'
#' Applies the Balanced Correlation Network transformation to a correlation
#' matrix by comparing each value with values in its row and column. For a
#' `BufferingPrediction` object, uses its stored correlations, which must first
#' be computed with [correlate()]. `BaCoN_slow()` provides the original R
#' implementation for matrix inputs.
#'
#' @param input_matrix A numeric correlation matrix with row and column names,
#'   or, for `BaCoN()`, a `BufferingPrediction` object with computed correlations.
#' @param cf Correction factor used when comparing correlation values.
#'   Defaults to 0.05.
#' @param verbose Whether to show progress for `BaCoN_slow()`. Accepted for
#'   compatibility by `BaCoN()`, which does not display progress.
#'
#' @returns For a matrix, a BaCoN score matrix with the same dimensions and
#'   names. Its `BaCoN_attributes` attribute contains the sum of the number of
#'   rows and columns as `y`. For a `BufferingPrediction`, an updated object
#'   containing the scores, accessible with [bacon_scores()].
#' @examples
#' correlations <- matrix(c(0.2, -0.5, 0.8, 0.1), nrow = 2,
#'                        dimnames = list(c("gene1", "gene2"),
#'                                        c("gene3", "gene4")))
#' BaCoN(correlations, verbose = FALSE)
#' @export

## ---- BaCoN function ----

methods::setGeneric(
  "BaCoN",
  function(
    input_matrix,
    cf = 0.05,
    verbose = TRUE
  ) {
    methods::standardGeneric("BaCoN")
  },
  signature = "input_matrix"
)

#' @rdname BaCoN
#' @export
methods::setMethod(
  "BaCoN",
  "matrix",
  function(
    input_matrix,
    cf = 0.05,
    verbose = TRUE
  ) {
    output <- .Call(`_BaCoN_fast_bacon_cpp`, input_matrix, cf)
    dimnames(output) <- dimnames(input_matrix)
    attr(output, "BaCoN_attributes") <- list(
      y = nrow(input_matrix) + ncol(input_matrix)
    )
    output
  }
)

#' @rdname BaCoN
#' @export
BaCoN_slow <- function(input_matrix, cf = 0.05, verbose = TRUE) {
  .y <- nrow(input_matrix) + ncol(input_matrix)

  output <- list(
    merged = array(
      data = NA,
      dim = dim(input_matrix),
      dimnames = dimnames(input_matrix)
    )
  )

  output$rowwise <- rownames(input_matrix) |>
    purrr::map(~ input_matrix[.x, ]) |>
    purrr::map(baconize, .cf = cf, .progress = ifelse(verbose, "1/2...", FALSE))
  output$rowwise <- do.call(rbind, output$rowwise)

  output$colwise <- colnames(input_matrix) |>
    purrr::map(~ input_matrix[, .x]) |>
    purrr::map(baconize, .cf = cf, .progress = ifelse(verbose, "2/2...", FALSE))

  output$colwise <- do.call(cbind, output$colwise)

  .i <- !is.na(input_matrix) & input_matrix >= 0
  output$merged[.i] <- 1 - (output$rowwise[.i] + output$colwise[.i]) / .y

  .i <- !is.na(input_matrix) & input_matrix < 0
  output$merged[.i] <- -1 + (output$rowwise[.i] + output$colwise[.i]) / .y

  output <- output$merged

  attr(output, "BaCoN_attributes") <- list(y = .y)

  return(output)
}
