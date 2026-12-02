#' Check sampled BaCoN scores
#'
#' Recomputes scores for sampled row and column names and compares them with
#' the corresponding values in a BaCoN matrix.
#'
#' @param cormat Correlation matrix with row and column names.
#' @param bacon_mat BaCoN matrix with matching row and column names.
#' @param cf Correction factor used to compute the BaCoN matrix.
#' @param n Number of row names and column names to sample without replacement.
#'   Defaults to 1000 or the smaller matrix dimension, whichever is less.
#'   Must not exceed the number of rows or columns of `cormat`.
#'
#' @returns `TRUE` if all non-missing comparisons match, and `FALSE` otherwise.
#'   Missing comparisons are ignored. If no non-missing comparisons are
#'   available, a warning is issued and `TRUE` is returned.
#' @examples
#' correlations <- matrix(c(0.2, -0.5, 0.8, 0.1), nrow = 2,
#'                        dimnames = list(c("gene1", "gene2"),
#'                                        c("gene3", "gene4")))
#' scores <- BaCoN(correlations, verbose = FALSE)
#' BaCoN_sanity_check(correlations, scores, n = 2)
#' @export

BaCoN_sanity_check <- function(cormat, bacon_mat, cf = 0.05,
                               n = min(1000, nrow(cormat), ncol(cormat))) {

  y <- sum(dim(cormat)[1:2])

  .x <- data.frame(expression_gene = sample(rownames(cormat), n),
                   effect_gene = sample(colnames(cormat), n))

  .x$cor <- purrr::map2_dbl(.x$expression_gene, .x$effect_gene, \(.g1, .g2) {cormat[.g1,.g2]})
  .x$bacon <- purrr::map2_dbl(.x$expression_gene, .x$effect_gene, \(.g1, .g2) {bacon_mat[.g1,.g2]})


  .i <- which(.x$cor >= 0)

  .x[.i,"bacon_check"] <- purrr::map2_dbl(.x$expression_gene[.i], .x$effect_gene[.i],
                                              \(.g1, .g2) {1 - (sum(cormat[.g1,] > cormat[.g1,.g2] - cf, na.rm = T) + sum(cormat[,.g2] > cormat[.g1,.g2] - cf, na.rm = T)) / y})


  .i <- which(.x$cor < 0)

  .x[.i,"bacon_check"] <- purrr::map2_dbl(.x$expression_gene[.i], .x$effect_gene[.i],
                                             \(.g1, .g2) {-1 + (sum(cormat[.g1,] < cormat[.g1,.g2] + cf, na.rm = T) + sum(cormat[,.g2] < cormat[.g1,.g2] + cf, na.rm = T)) / y})


#  .d[cor >= 0, bacon_check := purrr::map2_dbl(expression_gene, effect_gene,
#                                              \(.g1, .g2) {1 - (sum(cormat[.g1,] > cormat[.g1,.g2] - cf, na.rm = T) + sum(cormat[,.g2] > cormat[.g1,.g2] - cf, na.rm = T)) / y})]
#  .d[cor < 0, bacon_check := purrr::map2_dbl(expression_gene, effect_gene,
#                                             \(.g1, .g2) {-1 + (sum(cormat[.g1,] < cormat[.g1,.g2] + cf, na.rm = T) + sum(cormat[,.g2] < cormat[.g1,.g2] + cf, na.rm = T)) / y})]

  .comparison <- .x$bacon == .x$bacon_check
  if (!any(!is.na(.comparison))) warning("No non-missing comparisons are available.")
  return(all(.comparison, na.rm = T))
}
