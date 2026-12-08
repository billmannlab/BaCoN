make_prediction_inputs <- function() {
  set.seed(42)
  cells <- paste0("cell", 1:6)
  expression <- matrix(
    rnorm(6 * 12),
    6,
    dimnames = list(cells, paste0("exp", 1:12))
  )
  fitness <- matrix(
    rnorm(6 * 10),
    6,
    dimnames = list(rev(cells), c(paste0("exp", 1:9), "fit10"))
  )
  cell_metadata <- data.table::data.table(
    cell_line = cells,
    batch = rep(c("a", "b"), each = 3)
  )
  gene_metadata <- data.table::data.table(
    symbol = c(colnames(expression), colnames(fitness))
  )
  list(
    expression = expression,
    fitness = fitness,
    cell_metadata = cell_metadata,
    gene_metadata = gene_metadata
  )
}

make_prediction <- function(inputs) {
  BufferingPrediction(
    inputs$expression,
    inputs$fitness,
    inputs$cell_metadata,
    inputs$gene_metadata
  )
}

test_that("stored experiments align assays and metadata", {
  inputs <- make_prediction_inputs()
  inputs$fitness <- inputs$fitness[-1, , drop = FALSE]
  inputs$cell_metadata <- inputs$cell_metadata[6:1]
  inputs$gene_metadata <- unique(inputs$gene_metadata)[.N:1]
  object <- make_prediction(inputs)
  shared <- intersect(rownames(inputs$expression), rownames(inputs$fitness))

  for (input in list(object@expression, object@fitness)) {
    expect_s4_class(input, "SummarizedExperiment")
    expect_identical(colnames(input), shared)
    expect_identical(
      as.character(SummarizedExperiment::colData(input)$cell_line),
      shared
    )
    expect_identical(
      as.character(SummarizedExperiment::rowData(input)$symbol),
      rownames(input)
    )
  }
  expect_identical(
    SummarizedExperiment::assay(object@expression),
    t(inputs$expression[shared, , drop = FALSE])
  )
  expect_identical(
    SummarizedExperiment::assay(object@fitness),
    t(inputs$fitness[shared, paste0("exp", 1:9), drop = FALSE])
  )
})

test_that(
  "constructor aligns shared cell lines and preserves genes and metadata", {
  inputs <- make_prediction_inputs()
  inputs$fitness <- inputs$fitness[-1, , drop = FALSE]
  object <- make_prediction(inputs)
  shared <- intersect(rownames(inputs$expression), rownames(inputs$fitness))

  expect_identical(
    expression_matrix(object),
    inputs$expression[shared, , drop = FALSE]
  )
  expect_identical(
    fitness(object),
    inputs$fitness[shared, paste0("exp", 1:9), drop = FALSE]
  )
  expect_identical(object@cell_line_metadata, inputs$cell_metadata)
  expect_identical(object@gene_metadata, inputs$gene_metadata)
  expect_null(correlations(object))
  expect_null(bacon_scores(object))
})

test_that("constructor filters genes using overlapping cell lines", {
  expression <- matrix(
    c(2, 0, 100, 0, 1, 0),
    3,
    dimnames = list(c("a", "b", "extra"), c("g1", "g2"))
  )
  fitness <- matrix(1:6, 2, dimnames = list(c("b", "a"), c("g2", "g1", "g3")))
  object <- BufferingPrediction(
    expression,
    fitness,
    expression_threshold = 0.75
  )

  expect_identical(
    expression_matrix(object),
    expression[c("a", "b"), "g1", drop = FALSE]
  )
  expect_identical(fitness(object), fitness[c("a", "b"), "g1", drop = FALSE])
})

test_that("constructor can retain independent fitness genes", {
  expression <- matrix(
    c(2, 0, 100, 0, 1, 0),
    3,
    dimnames = list(c("a", "b", "extra"), c("g1", "g2"))
  )
  fitness <- matrix(1:6, 2, dimnames = list(c("b", "a"), c("g2", "g1", "g3")))
  object <- BufferingPrediction(
    expression,
    fitness,
    expression_threshold = 0.75,
    match_fitness_genes = FALSE
  )

  expect_identical(
    expression_matrix(object),
    expression[c("a", "b"), "g1", drop = FALSE]
  )
  expect_identical(fitness(object), fitness[c("a", "b"), , drop = FALSE])
  expect_identical(
    dimnames(correlations(correlate(object))),
    list("g1", c("g2", "g1", "g3"))
  )
})

test_that("constructor rejects invalid matrices and identifiers", {
  inputs <- make_prediction_inputs()
  expect_error(
    BufferingPrediction(as.data.frame(inputs$expression), inputs$fitness),
    "numeric matrices"
  )
  nonnumeric <- inputs$expression
  storage.mode(nonnumeric) <- "character"
  expect_error(
    BufferingPrediction(nonnumeric, inputs$fitness),
    "numeric matrices"
  )
  for (names in list(
    NULL,
    rep("duplicate", 6),
    c(NA, paste0("cell", 2:6)),
    c("", paste0("cell", 2:6))
  )) {
    invalid <- inputs$expression
    rownames(invalid) <- names
    expect_error(BufferingPrediction(invalid, inputs$fitness), "names")
  }
  invalid <- inputs$expression
  colnames(invalid)[2] <- colnames(invalid)[1]
  expect_error(BufferingPrediction(invalid, inputs$fitness), "names")
  rownames(inputs$fitness) <- paste0("other", 1:6)
  expect_error(make_prediction(inputs), "no shared cell lines")
})

test_that(
  "correlations and BaCoN update the object and preserve matrix behavior", {
  object <- make_prediction(make_prediction_inputs())
  expect_error(BaCoN(object, verbose = FALSE), "call correlate")
  correlated <- correlate(object, method = "spearman")
  expected <- stats::cor(
    expression_matrix(object),
    fitness(object),
    use = "pairwise.complete.obs",
    method = "spearman"
  )
  expect_equal(correlations(correlated), expected)
  scored <- BaCoN(correlated, cf = 0.1, verbose = FALSE)
  expect_s4_class(scored, "BufferingPrediction")
  expect_equal(bacon_scores(scored), BaCoN(expected, cf = 0.1, verbose = FALSE))
  expect_null(bacon_scores(correlate(scored)))
  expect_null(correlations(object))
})

test_that("whitening matches the transposed workflow and clears results", {
  inputs <- make_prediction_inputs()
  original <- make_prediction(inputs)
  scored <- BaCoN(correlate(original), verbose = FALSE)

  for (method in c("Cholesky", "PCA")) {
    result <- whiten_input(scored, method = method)
    for (accessor in list(expression_matrix, fitness)) {
      input <- accessor(original)
      expected <- t(whitening::whiten(t(input), method = method))
      dimnames(expected) <- dimnames(input)
      expect_equal(accessor(result), expected)
      expect_identical(dimnames(accessor(result)), dimnames(input))
      expect_equal(
        stats::cov(t(accessor(result))),
        diag(nrow(input)),
        ignore_attr = TRUE,
        tolerance = 1e-7
      )
    }
    expect_identical(result@cell_line_metadata, inputs$cell_metadata)
    expect_identical(result@gene_metadata, inputs$gene_metadata)
    expect_null(correlations(result))
    expect_null(bacon_scores(result))
  }
  expect_identical(expression_matrix(original), inputs$expression)
  expect_identical(
    fitness(original),
    inputs$fitness[
      rownames(inputs$expression),
      paste0("exp", 1:9),
      drop = FALSE
    ]
  )
  expect_error(whiten_input(original, method = "invalid"), "arg")
})

test_that("the pipeline works with whitening attached", {
  if (!"package:whitening" %in% search()) {
    library(whitening)
    on.exit(detach("package:whitening", unload = FALSE))
  }
  object <- make_prediction(make_prediction_inputs())
  result <- object |>
    whiten_input(method = "Cholesky") |>
    correlate() |>
    BaCoN(verbose = FALSE)

  expect_s4_class(result, "BufferingPrediction")
  expect_equal(
    bacon_scores(result),
    BaCoN(correlations(result), verbose = FALSE)
  )
})

test_that("ComBat matches matrix correction and clears results", {
  inputs <- make_prediction_inputs()
  object <- BaCoN(correlate(make_prediction(inputs)), verbose = FALSE)
  result <- combat(object, method = "batch")
  for (accessor in list(expression_matrix, fitness)) {
    expected <- combat_correction(
      accessor(object),
      "batch",
      axis = "cell_lines",
      cell_line_covariates = inputs$cell_metadata
    )
    expect_equal(accessor(result), expected)
  }
  expect_identical(result@cell_line_metadata, inputs$cell_metadata)
  expect_identical(result@gene_metadata, inputs$gene_metadata)
  expect_null(correlations(result))
  expect_null(bacon_scores(result))
})
