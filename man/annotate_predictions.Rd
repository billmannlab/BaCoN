% Generated from documentation in R/annotate_predictions.R
\name{annotate_predictions}
\alias{annotate_predictions}
\alias{annotate_predictions,BufferingPrediction-method}
\title{Annotate ranked buffering predictions}
\usage{
annotate_predictions(object, predictions, true_positive_pairs, proximity_pairs,
  protected_pairs = true_positive_pairs, protect_self_pairs = TRUE,
  count_self_pairs_as_positive = TRUE, coex_z_score = 3, include_fdr = TRUE)

\S4method{annotate_predictions}{BufferingPrediction}(object, predictions,
  true_positive_pairs, proximity_pairs, protected_pairs = true_positive_pairs,
  protect_self_pairs = TRUE, count_self_pairs_as_positive = TRUE,
  coex_z_score = 3, include_fdr = TRUE)
}
\arguments{
\item{object}{A \code{BufferingPrediction} object containing expression data.}
\item{predictions}{A data frame with \code{expression_gene} and \code{fitness_gene} columns, ordered by rank.}
\item{true_positive_pairs, protected_pairs}{Named lists of character vectors of sorted gene pairs, as produced by \code{\link{sort_gene_pairs}()}. Protected pairs are excluded from false positives; by default they match the true positives. Use \code{list()} for an empty collection. True-positive set names become output column names and must not conflict with existing or annotation columns.}
\item{proximity_pairs}{Character vector of sorted proximal gene pairs. Use \code{character()} for an empty set.}
\item{protect_self_pairs, count_self_pairs_as_positive}{Whether self-pairs are protected or counted as true positives, respectively. Both default to \code{TRUE}.}
\item{coex_z_score}{Minimum expression correlation z-score for flagging coexpressed predictions for the same fitness gene.}
\item{include_fdr}{Whether to calculate the cumulative FDR estimate.}
}
\value{
The predictions with a column for each true-positive set, combined \code{true_positive} and \code{protected} flags, \code{sorted_pair}, \code{proximity} and \code{coexpressed} columns, and, if requested, an \code{FDR} estimate. The FDR is the cumulative number of unprotected coexpressed or proximal pairs divided by that number plus the cumulative number of true-positive pairs.
}
\description{
Annotate ranked predictions with reference, proximity, and coexpression flags.
Predictions must be ordered by rank: coexpression flags later predictions against earlier predictions for the same fitness gene.
}
\examples{
expression <- matrix(
  c(1, 2, 3, 4, 1, 2, 3, 4, 1, 4, 2, 3), 4,
  dimnames = list(paste0("cell", 1:4), c("A", "B", "C"))
)
object <- BufferingPrediction(expression, expression)
predictions <- data.frame(expression_gene = c("A", "B"), fitness_gene = "C")
annotate_predictions(
  object, predictions, true_positive_pairs = list(paralog = "A;C"),
  proximity_pairs = "B;C", coex_z_score = 0
)
}
