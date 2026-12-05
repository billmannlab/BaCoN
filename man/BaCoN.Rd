\name{BaCoN}
\alias{BaCoN}
\alias{BaCoN_slow}
\alias{BaCoN,matrix-method}
\alias{BaCoN,BufferingPrediction-method}
\title{Calculate BaCoN scores}
\usage{
BaCoN(input_matrix, cf = 0.05, verbose = TRUE)

\S4method{BaCoN}{matrix}(input_matrix, cf = 0.05, verbose = TRUE)

\S4method{BaCoN}{BufferingPrediction}(input_matrix, cf = 0.05, verbose = TRUE)

BaCoN_slow(input_matrix, cf = 0.05, verbose = TRUE)
}
\arguments{
\item{input_matrix}{A numeric correlation matrix with row and column names,
or, for \code{BaCoN()}, a \code{BufferingPrediction} object with computed correlations.}

\item{cf}{Correction factor used when comparing correlation values. Defaults to 0.05.}

\item{verbose}{Whether to show progress for \code{BaCoN_slow()}. Accepted for
compatibility by \code{BaCoN()}, which does not display progress.}
}
\value{
For a matrix, a BaCoN score matrix with the same dimensions and names.
Its \code{BaCoN_attributes} attribute contains the sum of the number of rows
and columns as \code{y}. For a \code{BufferingPrediction}, an updated object
containing the scores, accessible with \code{\link[=bacon_scores]{bacon_scores()}}.
}
\description{
Applies the Balanced Correlation Network transformation to a correlation
matrix by comparing each value with values in its row and column. For a
\code{BufferingPrediction} object, uses its stored correlations, which must first
be computed with \code{\link[=correlate]{correlate()}}. \code{BaCoN_slow()} provides the original R
implementation for matrix inputs.
}
\examples{
correlations <- matrix(c(0.2, -0.5, 0.8, 0.1), nrow = 2,
                       dimnames = list(c("gene1", "gene2"),
                                       c("gene3", "gene4")))
BaCoN(correlations, verbose = FALSE)
}
