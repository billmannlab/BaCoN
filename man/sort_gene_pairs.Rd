\name{sort_gene_pairs}
\alias{sort_gene_pairs}
\title{Sort genes within pairs}
\usage{
sort_gene_pairs(g1, g2, sep = ";", pairs, pair_sep = ";", invert = FALSE)
}
\arguments{
\item{g1, g2}{Gene vectors of equal length. Supply these together instead of \code{pairs}.}
\item{sep}{Separator used in the output pairs.}
\item{pairs}{Character vector of gene-pair strings. Supply this instead of \code{g1} and \code{g2}.}
\item{pair_sep}{Separator used in the input pair strings.}
\item{invert}{Whether to sort genes in descending rather than ascending order.}
}
\value{A character vector of sorted gene-pair strings.}
\description{
Creates consistently ordered gene-pair strings from two gene vectors or
from a vector of existing pair strings.
}
\examples{
sort_gene_pairs(c("B", "A"), c("A", "C"))
sort_gene_pairs(pairs = c("B;A", "C;A"))
}
