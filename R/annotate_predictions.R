#' Annotate ranked buffering predictions
#'
#' Annotate ranked predictions with reference, proximity, and coexpression
#' flags.
#' Predictions must be ordered by rank: coexpression flags later predictions
#' against earlier predictions for the same fitness gene.
#'
#' @param object A `BufferingPrediction` object containing expression data.
#' @param predictions A data frame with `expression_gene` and `fitness_gene`
#'   columns, ordered by rank.
#' @param true_positive_pairs,protected_pairs Named lists of character vectors
#'   of sorted gene pairs, as produced by [sort_gene_pairs()]. Protected pairs
#'   are excluded from false positives; by default they match the true
#'   positives.
#'   Use `list()` for an empty collection. True-positive set names become output
#'   column names and must not conflict with existing or annotation columns.
#' @param proximity_pairs Character vector of sorted proximal gene pairs. Use
#'   `character()` for an empty set.
#' @param protect_self_pairs,count_self_pairs_as_positive Whether
#'   self-pairs are protected or counted as true positives, respectively. Both
#'   default to `TRUE`.
#' @param coex_z_score Minimum expression correlation z-score for flagging
#'   coexpressed predictions for the same fitness gene.
#' @param include_fdr Whether to calculate the cumulative FDR estimate.
#' @return The predictions with a column for each true-positive set, combined
#'   `true_positive` and `protected` flags, `sorted_pair`, `proximity` and
#'   `coexpressed` columns, and, if requested, an `FDR` estimate. The FDR is
#'   the cumulative number of unprotected coexpressed or proximal pairs divided
#'   by that number plus the cumulative number of true-positive pairs.
#' @examples
#' expression <- matrix(
#'   c(1, 2, 3, 4, 1, 2, 3, 4, 1, 4, 2, 3), 4,
#'   dimnames = list(paste0("cell", 1:4), c("A", "B", "C"))
#' )
#' object <- BufferingPrediction(expression, expression)
#' predictions <- data.frame(expression_gene = c("A", "B"), fitness_gene = "C")
#' annotate_predictions(
#'   object, predictions, true_positive_pairs = list(paralog = "A;C"),
#'   proximity_pairs = "B;C", coex_z_score = 0
#' )
#' @export
methods::setGeneric(
  "annotate_predictions",
  function(
    object,
    predictions,
    true_positive_pairs,
    proximity_pairs,
    protected_pairs = true_positive_pairs,
    protect_self_pairs = TRUE,
    count_self_pairs_as_positive = TRUE,
    coex_z_score = 3,
    include_fdr = TRUE
  ) {
    methods::standardGeneric("annotate_predictions")
  }
)

#' @rdname annotate_predictions
#' @export
methods::setMethod(
  "annotate_predictions",
  "BufferingPrediction",
  function(
    object,
    predictions,
    true_positive_pairs,
    proximity_pairs,
    protected_pairs = true_positive_pairs,
    protect_self_pairs = TRUE,
    count_self_pairs_as_positive = TRUE,
    coex_z_score = 3,
    include_fdr = TRUE
  ) {
    if (
      is.null(true_positive_pairs) ||
        is.null(protected_pairs) ||
        is.null(proximity_pairs)
    ) {
      stop(
        "Provide reference and proximity pairs; use an empty list or ",
        "character() for an empty set."
      )
    }

    .predictions <- as.data.frame(predictions)
    .names <- names(true_positive_pairs)
    if (
      length(true_positive_pairs) &&
        (is.null(.names) ||
           anyNA(.names) ||
           any(!nzchar(.names)) ||
           anyDuplicated(.names))
    ) {
      stop("True-positive sets must have unique, non-empty names.")
    }
    if (
      any(
        .names %in%
          c(
            names(.predictions),
            "sorted_pair",
            "true_positive",
            "protected",
            "proximity",
            "coexpressed",
            "FDR"
          )
      )
    ) {
      stop(
        "True-positive set names must not conflict with prediction or ",
        "annotation columns."
      )
    }
    .predictions$sorted_pair <- sort_gene_pairs(
      .predictions$expression_gene,
      .predictions$fitness_gene
    )
    for (.name in names(true_positive_pairs)) {
      .predictions[[.name]] <- .predictions$sorted_pair %in%
        true_positive_pairs[[.name]]
    }
    .self <- .predictions$expression_gene == .predictions$fitness_gene
    .predictions$true_positive <- .predictions$sorted_pair %in%
      unlist(true_positive_pairs, use.names = FALSE) |
      (count_self_pairs_as_positive & .self)
    .predictions$protected <- .predictions$sorted_pair %in%
      unlist(protected_pairs, use.names = FALSE) |
      (protect_self_pairs & .self)
    .predictions$proximity <- .predictions$sorted_pair %in% proximity_pairs

    .coexpression <- stats::cor(
      expression_matrix(object),
      use = "pairwise.complete.obs"
    )
    diag(.coexpression) <- NA
    .coexpression <- (.coexpression - mean(.coexpression, na.rm = TRUE)) /
      stats::sd(.coexpression, na.rm = TRUE)
    .predictions$coexpressed <- FALSE
    for (.group in split(
      seq_len(nrow(.predictions)),
      .predictions$fitness_gene
    )) {
      .genes <- .predictions$expression_gene[.group]
      .coex <- .coexpression[.genes, .genes, drop = FALSE]
      .coex[lower.tri(.coex, diag = TRUE)] <- NA
      .predictions$coexpressed[.group] <- colSums(
        .coex >= coex_z_score,
        na.rm = TRUE
      ) >
        0
    }

    if (include_fdr) {
      .fp <- cumsum(
        (.predictions$coexpressed | .predictions$proximity) &
          !.predictions$protected
      )
      .predictions$FDR <- .fp / (.fp + cumsum(.predictions$true_positive))
    }
    .predictions
  }
)
