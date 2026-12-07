#' Rank buffering predictions
#'
#' @param object A `BufferingPrediction` object with computed BaCoN scores.
#' @param pairs Maximum number of predictions to return.
#' @param paralog_pairs,proximity_pairs Character vectors of sorted gene pairs,
#'   as produced by [sort_gene_pairs()].
#' @param coex_z_score Minimum expression correlation z-score for flagging
#'   coexpressed predictions for the same fitness gene.
#' @param include_FDR Whether to calculate the cumulative FDR estimate.
#' @return A data frame of ranked positive-scoring gene pairs with correlations,
#'   pair annotations and, if requested, a cumulative FDR estimate. The FDR is
#'   the cumulative number of coexpressed or proximal pairs divided by that
#'   number plus the cumulative number of paralog pairs.
#' @export
methods::setGeneric("top_predictions", function(object, pairs = 10000, paralog_pairs,
                                                proximity_pairs, coex_z_score = 3,
                                                include_FDR = TRUE) {
  methods::standardGeneric("top_predictions")
})

#' @rdname top_predictions
#' @export
methods::setMethod("top_predictions", "BufferingPrediction", function(object, pairs = 10000,
                                                                       paralog_pairs, proximity_pairs,
                                                                       coex_z_score = 3, include_FDR = TRUE) {
  if (is.null(object@bacon_scores)) stop("BaCoN scores have not been computed; call BaCoN() first.")

  .scores <- object@bacon_scores
  .indices <- which(!is.na(.scores) & .scores > 0, arr.ind = TRUE)
  .correlations <- if (is.null(object@correlations)) rep(NA_real_, nrow(.indices)) else object@correlations[.indices]
  .order <- head(order(.scores[.indices], .correlations, decreasing = TRUE), pairs)
  .indices <- .indices[.order, , drop = FALSE]

  .predictions <- data.frame(expression_gene = rownames(.scores)[.indices[, 1]],
                             fitness_gene = colnames(.scores)[.indices[, 2]],
                             score = .scores[.indices], correlation = .correlations[.order],
                             rank = seq_len(nrow(.indices)))
  .predictions$sorted_pair <- sort_gene_pairs(.predictions$expression_gene, .predictions$fitness_gene)
  .predictions$paralog <- .predictions$sorted_pair %in% paralog_pairs
  .predictions$proximity <- .predictions$sorted_pair %in% proximity_pairs

  .coexpression <- stats::cor(object@expression, use = "pairwise.complete.obs")
  diag(.coexpression) <- NA
  .coexpression <- (.coexpression - mean(.coexpression, na.rm = TRUE)) /
    stats::sd(.coexpression, na.rm = TRUE)
  .predictions$coexpressed <- FALSE
  for (.group in split(seq_len(nrow(.predictions)), .predictions$fitness_gene)) {
    .genes <- .predictions$expression_gene[.group]
    .coex <- .coexpression[.genes, .genes, drop = FALSE]
    .coex[lower.tri(.coex, diag = TRUE)] <- NA
    .predictions$coexpressed[.group] <- colSums(.coex >= coex_z_score, na.rm = TRUE) > 0
  }

  if (include_FDR) {
    .fp <- cumsum(.predictions$coexpressed | .predictions$proximity)
    .predictions$FDR <- .fp / (.fp + cumsum(.predictions$paralog))
  }
  .predictions
})
