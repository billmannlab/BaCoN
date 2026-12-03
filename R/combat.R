#' Correct buffering prediction inputs with ComBat
#'
#' Apply [combat_correction()] to both matrices using the stored metadata.
#' Previously computed correlations and BaCoN scores are cleared.
#'
#' @param object A `BufferingPrediction` object.
#' @param method Metadata column containing batch labels.
#' @param axis Correct batches across `"cell_lines"` or `"genes"`.
#' @param cell_line_column Name of the cell-line identifier column.
#' @param gene_column Name of the gene identifier column.
#' @return An updated `BufferingPrediction` object.
#' @export
methods::setGeneric("combat", function(object, method, axis = c("cell_lines", "genes"),
                                       cell_line_column = "cell_line", gene_column = "symbol") {
  methods::standardGeneric("combat")
})

#' @rdname combat
#' @export
methods::setMethod("combat", "BufferingPrediction",
                   function(object, method, axis = c("cell_lines", "genes"),
                            cell_line_column = "cell_line", gene_column = "symbol") {
  axis <- match.arg(axis)

  for (.slot in c("expression", "fitness")) {
    methods::slot(object, .slot) <- combat_correction(
      methods::slot(object, .slot), method, axis,
      cell_line_covariates = object@cell_line_metadata,
      cell_line_column = cell_line_column,
      gene_covariates = object@gene_metadata,
      gene_column = gene_column
    )
  }

  object@correlations <- NULL
  object@bacon_scores <- NULL
  object
})
