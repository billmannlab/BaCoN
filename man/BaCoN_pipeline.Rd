\name{BaCoN_pipeline}
\alias{BaCoN_pipeline}
\title{Compute and cache correlation and BaCoN matrices}
\usage{
BaCoN_pipeline(expression_matrix, effect_matrix, cor_method = "pearson",
  cache_path, bacon_correction_factor = 0.05, pairs_to_remove = NULL,
  cache_file_suffix = "no_proximity_pairs_1e7_bp", record_runtime = FALSE,
  verbose = TRUE)
}
\arguments{
\item{expression_matrix}{Numeric matrix of expression measurements, with cell lines in rows and genes in columns.}
\item{effect_matrix}{Numeric matrix of fitness measurements, with cell lines in rows and genes in columns. Row names must match \code{expression_matrix} in the same order.}
\item{cor_method}{Correlation method passed to \code{\link[stats:cor]{stats::cor()}}.}
\item{cache_path}{Directory for cached matrices.}
\item{bacon_correction_factor}{Correction factor passed to \code{\link{BaCoN}()}.}
\item{pairs_to_remove}{Optional character vector of sorted gene pairs to set to missing before computing the adjusted BaCoN matrix.}
\item{cache_file_suffix}{Suffix for the adjusted matrix cache files.}
\item{record_runtime}{Whether to save the start and end times of the unadjusted BaCoN calculation in the cache directory.}
\item{verbose}{Whether to print progress messages.}
}
\value{
\code{NULL} when a job is started. When all cache files exist, an array containing
the correlation and BaCoN matrices, with analysis details in a
\code{BaCoN_attributes} attribute. If \code{pairs_to_remove} is supplied, the array
also contains the adjusted matrices.
}
\description{
Computes correlations between expression and fitness measurements and
transforms them into BaCoN scores. If requested, also computes matrices
with specified gene pairs removed.
}
\details{
The matrices are calculated in an RStudio job when cache files are missing.
Call the function again after the job finishes to read the results. Cache
files are reused by name without checking the inputs or settings; use a new
cache directory when these change.
}
