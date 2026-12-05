#' Buffering prediction inputs
#'
#' Store expression and fitness matrices aligned to their shared cell lines.
#' Cell lines are rows and genes are columns. By default, fitness genes are
#' restricted to those present in expression, in expression-gene order. Metadata
#' is retained as supplied for use by future processing methods.
#'
#' @param expression,fitness Numeric matrices with unique cell-line and gene names.
#' @param cell_line_metadata,gene_metadata Optional metadata for later correction.
#' @param expression_threshold Optional minimum mean expression. Genes must have
#'   a mean strictly greater than this value across shared cell lines. `NULL`
#'   keeps all expression genes.
#' @param match_fitness_genes If `TRUE`, retain only fitness genes present in
#'   expression after threshold filtering, in expression-gene order. If `FALSE`,
#'   retain all fitness genes in their original order.
#' @return A `BufferingPrediction` object.
#' @slot expression Expression matrix aligned to shared cell lines.
#' @slot fitness Fitness matrix aligned to shared cell lines.
#' @slot cell_line_metadata Optional cell-line metadata.
#' @slot gene_metadata Optional gene metadata.
#' @slot correlations Correlation matrix, or `NULL` if not computed.
#' @slot bacon_scores BaCoN score matrix, or `NULL` if not computed.
#' @exportClass BufferingPrediction
methods::setClass(
  "BufferingPrediction",
  slots = c(expression = "matrix", fitness = "matrix",
            cell_line_metadata = "ANY", gene_metadata = "ANY",
            correlations = "ANY", bacon_scores = "ANY"),
  prototype = list(correlations = NULL, bacon_scores = NULL)
)

methods::setValidity("BufferingPrediction", function(object) {
  for (.matrix in list(object@expression, object@fitness)) {
    if (!is.numeric(.matrix)) return("Expression and fitness must be numeric matrices.")
    for (.names in dimnames(.matrix)) {
      if (is.null(.names) || anyNA(.names) || any(!nzchar(.names)) ||
          anyDuplicated(.names)) {
        return("Cell-line and gene names must be non-empty, non-missing and unique.")
      }
    }
    if (is.null(rownames(.matrix)) || is.null(colnames(.matrix))) {
      return("Cell-line and gene names must be provided.")
    }
  }

  if (nrow(object@expression) == 0L ||
      !identical(rownames(object@expression), rownames(object@fitness))) {
    return("Expression and fitness must have the same non-empty cell lines in the same order.")
  }

  .expected <- list(rownames = colnames(object@expression),
                    colnames = colnames(object@fitness))
  for (.result in list(object@correlations, object@bacon_scores)) {
    if (!is.null(.result) &&
        (!is.matrix(.result) || !is.numeric(.result) ||
         !identical(unname(dimnames(.result)), unname(.expected)))) {
      return("Correlation and BaCoN results must be numeric matrices matching the expression and fitness genes.")
    }
  }

  TRUE
})

#' @rdname BufferingPrediction-class
#' @export
BufferingPrediction <- function(expression, fitness, cell_line_metadata = NULL,
                                gene_metadata = NULL, expression_threshold = NULL,
                                match_fitness_genes = TRUE) {
  for (.matrix in list(expression = expression, fitness = fitness)) {
    if (!is.matrix(.matrix) || !is.numeric(.matrix)) {
      stop("Expression and fitness must be numeric matrices.")
    }
    for (.names in dimnames(.matrix)) {
      if (is.null(.names) || anyNA(.names) || any(!nzchar(.names)) ||
          anyDuplicated(.names)) {
        stop("Cell-line and gene names must be non-empty, non-missing and unique.")
      }
    }
    if (is.null(rownames(.matrix)) || is.null(colnames(.matrix))) {
      stop("Cell-line and gene names must be provided.")
    }
  }

  .shared <- intersect(rownames(expression), rownames(fitness))
  if (length(.shared) == 0L) stop("Expression and fitness have no shared cell lines.")

  expression <- expression[.shared, , drop = FALSE]
  fitness <- fitness[.shared, , drop = FALSE]
  if (!is.null(expression_threshold)) {
    .genes <- names(which(colMeans(expression) > expression_threshold))
    expression <- expression[, .genes, drop = FALSE]
  }
  if (match_fitness_genes) {
    fitness <- fitness[, intersect(colnames(expression), colnames(fitness)), drop = FALSE]
  }

  methods::new(
    "BufferingPrediction",
    expression = expression,
    fitness = fitness,
    cell_line_metadata = cell_line_metadata,
    gene_metadata = gene_metadata
  )
}

methods::setMethod("show", "BufferingPrediction", function(object) {
  cat("BufferingPrediction\n")
  cat("  Cell lines:", nrow(object@expression), "\n")
  cat("  Expression genes:", ncol(object@expression), "\n")
  cat("  Fitness genes:", ncol(object@fitness), "\n")
  cat("  Cell-line metadata:", if (is.null(object@cell_line_metadata)) "no" else "yes", "\n")
  cat("  Gene metadata:", if (is.null(object@gene_metadata)) "no" else "yes", "\n")
})
