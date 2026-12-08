% Generated from documentation in R/top_predictions.R
\name{top_predictions}
\alias{top_predictions}
\alias{top_predictions,BufferingPrediction-method}
\title{Rank buffering predictions}
\usage{
top_predictions(object, pairs = 10000)

\S4method{top_predictions}{BufferingPrediction}(object, pairs = 10000)
}
\arguments{
\item{object}{A \code{BufferingPrediction} object with computed BaCoN scores.}
\item{pairs}{Maximum number of predictions to return.}
}
\value{
A data frame of ranked positive-scoring gene pairs with correlations.
Use \code{\link{annotate_predictions}()} to add annotations and an FDR estimate.
}
\description{
Rank buffering predictions.
}
\examples{
set.seed(42)
measurements <- matrix(rnorm(50 * 4), nrow = 50,
                       dimnames = list(paste0("cell", 1:50), paste0("gene", 1:4)))
prediction <- BufferingPrediction(measurements, measurements)
prediction <- correlate(prediction)
prediction <- BaCoN(prediction, verbose = FALSE)
top_predictions(prediction, pairs = 5)
}
