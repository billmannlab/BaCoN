#' Whiten buffering prediction inputs
#'
#' Apply whitening separately to expression and fitness across cell lines,
#' following the BaCoN manuscript's transposed-matrix workflow. The returned
#' object retains the original dimension names; for PCA these identify the
#' transformed coordinates rather than the original cell-line measurements.
#'
#' @param object A `BufferingPrediction` object.
#' @param method Whitening method: `"ZCA"`, `"ZCA-cor"`, `"PCA"`,
#'   `"PCA-cor"`, or `"Cholesky"`.
#' @return An updated `BufferingPrediction` object.
#' @examples
#' set.seed(42)
#' x <- matrix(rnorm(80), 8,
#'   dimnames = list(paste0("cell", 1:8), paste0("gene", 1:10)))
#' object <- BufferingPrediction(x, x)
#' whitened <- whiten_input(object)
#' dim(expression_matrix(whitened))
#' @export
methods::setGeneric("whiten_input", function(object, method = "Cholesky") {
  methods::standardGeneric("whiten_input")
})

#' @rdname whiten_input
#' @export
methods::setMethod(
  "whiten_input",
  "BufferingPrediction",
  function(object, method = "Cholesky") {
    method <- match.arg(
      method,
      c("ZCA", "ZCA-cor", "PCA", "PCA-cor", "Cholesky")
    )

    for (.slot in c("expression", "fitness")) {
      .input <- methods::slot(object, .slot)
      .matrix <- SummarizedExperiment::assay(.input)
      .whitened <- whitening::whiten(.matrix, method = method)
      dimnames(.whitened) <- dimnames(.matrix)
      SummarizedExperiment::assay(.input) <- .whitened
      methods::slot(object, .slot) <- .input
    }

    object@correlations <- NULL
    object@bacon_scores <- NULL
    object
  }
)
