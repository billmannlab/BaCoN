#' Remove dependent cell lines
#'
#' Remove cell lines with non-finite values, zero or non-finite standard
#' deviation, or linear dependencies detected in the covariance matrix.
#'
#' @param x Numeric matrix with cell lines in rows and genes in columns, with
#'   at least as many columns as rows.
#' @param tolerance Relative eigenvalue threshold for detecting dependencies.
#' @param verbose Whether to print the removed cell lines and their reasons.
#' @return A matrix containing the retained cell lines in their original order.
#' @examples
#' x <- rbind(a = c(1, 2, 3, 4), b = c(2, 4, 6, 8), c = c(1, 4, 2, 3))
#' remove_dependent_cell_lines(x, verbose = FALSE)
#' @export
remove_dependent_cell_lines <- \(x, tolerance = 1e-10, verbose = TRUE) {
  if (nrow(x) > ncol(x)) {
    stop("Expected cell lines in rows and at least as many columns as rows.")
  }

  x <- t(x)
  cell_lines <- colnames(x)
  if (is.null(cell_lines)) {
    cell_lines <- as.character(seq_len(ncol(x)))
  }
  colnames(x) <- cell_lines

  non_finite <- colSums(!is.finite(x)) > 0
  sds <- apply(x, 2, stats::sd)
  invalid_sd <- !is.finite(sds) | sds == 0
  removed <- data.frame(
    cell_line = cell_lines[non_finite | invalid_sd],
    reason = ifelse(
      non_finite[non_finite | invalid_sd],
      "non-finite values",
      "zero or non-finite SD"
    )
  )
  x <- x[, !(non_finite | invalid_sd), drop = FALSE]

  eigenvalues <- numeric()
  while (ncol(x) > 0) {
    covariance <- stats::cov(x)
    eig <- eigen(covariance, symmetric = TRUE)
    eigenvalues <- eig$values
    small <- which(eigenvalues < max(eigenvalues) * tolerance)
    if (!length(small)) {
      break
    }

    scores <- rowSums(eig$vectors[, small, drop = FALSE]^2)
    remove <- which.max(scores)
    removed <- rbind(
      removed,
      data.frame(
        cell_line = colnames(x)[remove],
        reason = "linear dependency"
      )
    )
    x <- x[, -remove, drop = FALSE]
  }

  if (verbose && nrow(removed) > 0) {
    message(sprintf("%s: %s\n", removed$cell_line, removed$reason))
  }
  t(x)
}
