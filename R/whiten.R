#' Whiten buffering prediction inputs
#'
#' Apply whitening separately to expression and fitness across cell lines,
#' following the BaCoN manuscript's transposed-matrix workflow. The returned
#' object retains the original dimension names; for PCA these identify the
#' transformed coordinates rather than the original cell-line measurements.
#'
#' @param object A `BufferingPrediction` object.
#' @param method Whitening method, either `"Cholesky"` or `"PCA"`.
#' @return An updated `BufferingPrediction` object.
#' @export
methods::setGeneric("whiten", function(object, method = "Cholesky") {
  methods::standardGeneric("whiten")
})

#' @rdname whiten
#' @export
methods::setMethod(
  "whiten",
  "BufferingPrediction",
  function(object, method = "Cholesky") {
    method <- match.arg(
      method,
      c("ZCA", "ZCA-cor", "PCA", "PCA-cor", "Cholesky")
    )

    for (.slot in c("expression", "fitness")) {
      .matrix <- methods::slot(object, .slot)
      .whitened <- t(whitening::whiten(t(.matrix), method = method))
      dimnames(.whitened) <- dimnames(.matrix)
      methods::slot(object, .slot) <- .whitened
    }

    object@correlations <- NULL
    object@bacon_scores <- NULL
    object
  }
)
