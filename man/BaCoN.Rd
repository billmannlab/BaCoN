\name{BaCoN}
\alias{BaCoN}
\title{Transform a correlation matrix into a BaCoN matrix}
\usage{
BaCoN(input_matrix, cf = 0.05, verbose = TRUE)
}
\arguments{
\item{input_matrix}{A numeric correlation matrix with row and column names.}

\item{cf}{Correction factor used when comparing correlation values. Defaults to 0.05.}

\item{verbose}{Whether to show progress.}
}
\value{
A matrix of BaCoN scores with the same dimensions and names as \code{input_matrix}.
Its \code{BaCoN_attributes} attribute contains the sum of the number of rows and
columns as \code{y}.
}
\description{
Applies the Balanced Correlation Network transformation to a correlation
matrix by comparing each value with values in its row and column.
}
\examples{
correlations <- matrix(c(0.2, -0.5, 0.8, 0.1), nrow = 2,
                       dimnames = list(c("gene1", "gene2"),
                                       c("gene3", "gene4")))
BaCoN(correlations, verbose = FALSE)
}
