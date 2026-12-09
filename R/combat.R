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
#' @examples
#' set.seed(42)
#' x <- matrix(rnorm(80), 8,
#'   dimnames = list(paste0("cell", 1:8), paste0("gene", 1:10)))
#' metadata <- data.table::data.table(
#'   cell_line = rownames(x), batch = rep(c("a", "b"), each = 4)
#' )
#' object <- BufferingPrediction(x, x, cell_line_metadata = metadata)
#' corrected <- combat(object, method = "batch")
#' expression_matrix(corrected)
#' @export
methods::setGeneric(
  "combat",
  function(
    object,
    method,
    axis = c("cell_lines", "genes"),
    cell_line_column = "cell_line",
    gene_column = "symbol"
  ) {
    methods::standardGeneric("combat")
  }
)

#' @rdname combat
#' @export
methods::setMethod(
  "combat",
  "BufferingPrediction",
  function(
    object,
    method,
    axis = c("cell_lines", "genes"),
    cell_line_column = "cell_line",
    gene_column = "symbol"
  ) {
    axis <- match.arg(axis)

    for (.slot in c("expression", "fitness")) {
      .input <- methods::slot(object, .slot)
      .corrected <- combat_correction(
        t(SummarizedExperiment::assay(.input)),
        method,
        axis,
        cell_line_covariates = object@cell_line_metadata,
        cell_line_column = cell_line_column,
        gene_covariates = object@gene_metadata,
        gene_column = gene_column
      )
      SummarizedExperiment::assay(.input) <- t(.corrected)
      methods::slot(object, .slot) <- .input
    }

    object@correlations <- NULL
    object@bacon_scores <- NULL
    object
  }
)
