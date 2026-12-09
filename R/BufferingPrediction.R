#' Buffering prediction inputs
#'
#' Store expression and fitness as SummarizedExperiment objects aligned to their
#' shared cell lines. Input matrices have cell lines as rows and genes as
#' columns; stored assays have genes as rows and cell lines as columns. By
#' default, fitness genes are
#' restricted to those present in expression, in expression-gene order. Metadata
#' is retained as supplied and, when identifier columns are available, aligned
#' to each experiment's rows and columns.
#'
#' @param expression,fitness Numeric matrices with unique cell-line and gene
#'   names.
#' @param cell_line_metadata,gene_metadata Optional metadata for later
#'   correction.
#'   A `cell_line` column aligns cell-line metadata to `colData()`; a `symbol`
#'   column aligns gene metadata to `rowData()`. The first match is used for
#'   duplicate identifiers, and unmatched identifiers have missing metadata.
#' @param expression_threshold Optional minimum mean expression. Genes must have
#'   a mean strictly greater than this value across shared cell lines. `NULL`
#'   keeps all expression genes.
#' @param match_fitness_genes If `TRUE`, retain only fitness genes present in
#'   expression after threshold filtering, in expression-gene order. If `FALSE`,
#'   retain all fitness genes in their original order.
#' @return A `BufferingPrediction` object.
#' @examples
#' cells <- paste0("cell", 1:3)
#' genes <- c("gene1", "gene2")
#' expression <- matrix(1:6, 3, dimnames = list(cells, genes))
#' fitness <- matrix(6:1, 3, dimnames = list(rev(cells), genes))
#' object <- BufferingPrediction(expression, fitness)
#' expression_matrix(object)
#' fitness(object)
#' @slot expression Expression SummarizedExperiment aligned to shared cell
#'   lines.
#' @slot fitness Fitness SummarizedExperiment aligned to shared cell lines.
#' @slot cell_line_metadata Optional cell-line metadata.
#' @slot gene_metadata Optional gene metadata.
#' @slot correlations Correlation matrix, or `NULL` if not computed.
#' @slot bacon_scores BaCoN score matrix, or `NULL` if not computed.
#' @importClassesFrom SummarizedExperiment SummarizedExperiment
#' @exportClass BufferingPrediction
methods::setClass(
  "BufferingPrediction",
  slots = c(
    expression = "SummarizedExperiment",
    fitness = "SummarizedExperiment",
    cell_line_metadata = "ANY",
    gene_metadata = "ANY",
    correlations = "ANY",
    bacon_scores = "ANY"
  ),
  prototype = list(correlations = NULL, bacon_scores = NULL)
)

methods::setValidity("BufferingPrediction", function(object) {
  for (.input in list(object@expression, object@fitness)) {
    .matrix <- SummarizedExperiment::assay(.input)
    if (!is.numeric(.matrix)) {
      return("Expression and fitness must be numeric matrices.")
    }
    for (.names in dimnames(.matrix)) {
      if (
        is.null(.names) ||
          anyNA(.names) ||
          any(!nzchar(.names)) ||
          anyDuplicated(.names)
      ) {
        return(
          "Cell-line and gene names must be non-empty, non-missing and unique."
        )
      }
    }
    if (is.null(rownames(.matrix)) || is.null(colnames(.matrix))) {
      return("Cell-line and gene names must be provided.")
    }
  }

  if (
    ncol(object@expression) == 0L ||
      !identical(colnames(object@expression), colnames(object@fitness))
  ) {
    return(
      paste0(
        "Expression and fitness must have the same non-empty cell lines ",
        "in the same order."
      )
    )
  }

  .expected <- list(
    rownames = rownames(object@expression),
    colnames = rownames(object@fitness)
  )
  for (.result in list(object@correlations, object@bacon_scores)) {
    if (
      !is.null(.result) &&
        (!is.matrix(.result) ||
           !is.numeric(.result) ||
           !identical(unname(dimnames(.result)), unname(.expected)))
    ) {
      return(
        paste0(
          "Correlation and BaCoN results must be numeric matrices matching ",
          "the expression and fitness genes."
        )
      )
    }
  }

  TRUE
})

#' @rdname BufferingPrediction-class
#' @export
BufferingPrediction <- function(
  expression,
  fitness,
  cell_line_metadata = NULL,
  gene_metadata = NULL,
  expression_threshold = NULL,
  match_fitness_genes = TRUE
) {
  for (.matrix in list(expression = expression, fitness = fitness)) {
    if (!is.matrix(.matrix) || !is.numeric(.matrix)) {
      stop("Expression and fitness must be numeric matrices.")
    }
    for (.names in dimnames(.matrix)) {
      if (
        is.null(.names) ||
          anyNA(.names) ||
          any(!nzchar(.names)) ||
          anyDuplicated(.names)
      ) {
        stop(
          "Cell-line and gene names must be non-empty, non-missing and unique."
        )
      }
    }
    if (is.null(rownames(.matrix)) || is.null(colnames(.matrix))) {
      stop("Cell-line and gene names must be provided.")
    }
  }

  .shared <- intersect(rownames(expression), rownames(fitness))
  if (length(.shared) == 0L) {
    stop("Expression and fitness have no shared cell lines.")
  }

  expression <- expression[.shared, , drop = FALSE]
  fitness <- fitness[.shared, , drop = FALSE]
  if (!is.null(expression_threshold)) {
    .genes <- names(which(colMeans(expression) > expression_threshold))
    expression <- expression[, .genes, drop = FALSE]
  }
  if (match_fitness_genes) {
    fitness <- fitness[,
      intersect(colnames(expression), colnames(fitness)),
      drop = FALSE
    ]
  }

  .as_experiment <- function(.matrix) {
    .experiment <- SummarizedExperiment::SummarizedExperiment(
      assays = list(counts = t(.matrix))
    )
    if (!is.null(cell_line_metadata)) {
      .metadata <- as.data.frame(cell_line_metadata)
      if ("cell_line" %in% names(.metadata)) {
        .metadata <- .metadata[
          match(colnames(.experiment), .metadata$cell_line),
          ,
          drop = FALSE
        ]
        rownames(.metadata) <- colnames(.experiment)
        SummarizedExperiment::colData(.experiment) <- methods::as(
          .metadata,
          "DataFrame"
        )
      }
    }
    if (!is.null(gene_metadata)) {
      .metadata <- as.data.frame(gene_metadata)
      if ("symbol" %in% names(.metadata)) {
        .metadata <- .metadata[
          match(rownames(.experiment), .metadata$symbol),
          ,
          drop = FALSE
        ]
        rownames(.metadata) <- rownames(.experiment)
        SummarizedExperiment::rowData(.experiment) <- methods::as(
          .metadata,
          "DataFrame"
        )
      }
    }
    .experiment
  }

  methods::new(
    "BufferingPrediction",
    expression = .as_experiment(expression),
    fitness = .as_experiment(fitness),
    cell_line_metadata = cell_line_metadata,
    gene_metadata = gene_metadata
  )
}

methods::setMethod("show", "BufferingPrediction", function(object) {
  cat("BufferingPrediction\n")
  cat("  Cell lines:", ncol(object@expression), "\n")
  cat("  Expression genes:", nrow(object@expression), "\n")
  cat("  Fitness genes:", nrow(object@fitness), "\n")
  cat(
    "  Cell-line metadata:",
    if (is.null(object@cell_line_metadata)) "no" else "yes",
    "\n"
  )
  cat(
    "  Gene metadata:",
    if (is.null(object@gene_metadata)) "no" else "yes",
    "\n"
  )
})
