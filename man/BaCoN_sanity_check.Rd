\name{BaCoN_sanity_check}
\alias{BaCoN_sanity_check}
\title{Check sampled BaCoN scores}
\usage{
BaCoN_sanity_check(cormat, bacon_mat, cf = 0.05,
  n = min(1000, nrow(cormat), ncol(cormat)))
}
\arguments{
\item{cormat}{Correlation matrix with row and column names.}
\item{bacon_mat}{BaCoN matrix with matching row and column names.}
\item{cf}{Correction factor used to compute the BaCoN matrix.}
\item{n}{Number of row names and column names to sample without replacement.
Defaults to 1000 or the smaller matrix dimension, whichever is less.
Must not exceed the number of rows or columns of \code{cormat}.}
}
\value{
\code{TRUE} if all non-missing comparisons match, and \code{FALSE} otherwise.
Missing comparisons are ignored. If no non-missing comparisons are
available, a warning is issued and \code{TRUE} is returned.
}
\description{
Recomputes scores for sampled row and column names and compares them with
the corresponding values in a BaCoN matrix.
}
\examples{
correlations <- matrix(c(0.2, -0.5, 0.8, 0.1), nrow = 2,
                       dimnames = list(c("gene1", "gene2"),
                                       c("gene3", "gene4")))
scores <- BaCoN(correlations, verbose = FALSE)
BaCoN_sanity_check(correlations, scores, n = 2)
}
