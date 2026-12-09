#' Correct matrix batches with ComBat
#'
#' Apply [sva::ComBat()] using cell-line or gene covariates as batch labels.
#'
#' @param matrix Numeric matrix with cell lines in rows and genes in columns.
#'   The function requires no more rows than columns.
#' @param method Column containing batch labels. For gene correction, only
#'   `"chromosome"` and `"chromosome_arm"` are handled.
#' @param axis Correct batches across `"cell_lines"` or `"genes"`.
#' @param cell_line_covariates Data table containing cell-line identifiers and
#'   the chosen batch column. Required for cell-line correction.
#' @param cell_line_column Name of the cell-line identifier column.
#' @param gene_covariates Data table containing gene identifiers and the
#'   chosen batch column. Required for gene correction.
#' @param gene_column Name of the gene identifier column.
#'
#' @return A batch-corrected matrix in the original orientation, or `NULL` for
#'   an unsupported gene correction method. Missing gene batch labels are
#'   assigned `"Unknown"`.
#' @examples
#' set.seed(42)
#' x <- matrix(rnorm(80), 8,
#'   dimnames = list(paste0("cell", 1:8), paste0("gene", 1:10)))
#' metadata <- data.table::data.table(
#'   cell_line = rownames(x), batch = rep(c("a", "b"), each = 4)
#' )
#' corrected <- combat_correction(
#'   x, method = "batch", cell_line_covariates = metadata
#' )
#' dim(corrected)
#' @import data.table
#' @importFrom stringr str_c
#' @export combat_correction

combat_correction <- function(
  matrix,
  method,
  axis = c("cell_lines", "genes"),
  cell_line_covariates,
  cell_line_column = "cell_line",
  gene_covariates,
  gene_column = "symbol"
) {
  axis <- match.arg(axis)

  stopifnot(
    "The matrix has to have cell lines as rows and genes as columns!" = nrow(
      matrix
    ) <=
      ncol(matrix)
  )

  if (axis == "cell_lines") {
    stopifnot(
      "The chosen method is not found in the covariate file!" = method %in%
        names(cell_line_covariates),
      "Not all cell lines in covariate file!" = all(
        rownames(matrix) %in% cell_line_covariates[, get(cell_line_column)]
      )
    )

    .batch <- cell_line_covariates[
      rownames(matrix),
      on = cell_line_column,
      get(method)
    ]
    return(t(sva::ComBat(t(matrix), batch = .batch)))
  }

  if (method %in% c("chromosome", "chromosome_arm")) {
    .batch <- dplyr::distinct(gene_covariates[,
                                .SD,
                                .SDcols = c(gene_column, method)
                              ])
    .batch <- .batch[colnames(matrix), on = gene_column]
    data.table::setnames(.batch, method, "batch")
    data.table::set(.batch, which(is.na(.batch[["batch"]])), "batch", "Unknown")

    if (.batch[, any(duplicated(get(gene_column)))]) {
      warning(str_c("Duplicated genes in batch information!"))
    }

    .batch <- .batch[, get("batch")]
    sva::ComBat(matrix, batch = .batch)
  }
}
