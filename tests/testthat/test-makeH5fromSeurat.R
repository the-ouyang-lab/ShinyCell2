test_that("makeH5fromSeurat supports assays smaller than the chunk size", {
  skip_if_not_installed("Seurat")

  # Small feature assays are valid and common in multi-omic single-cell data.
  # For example, an HTO assay may contain only a handful of sample tags.
  #
  # Previously, makeH5fromSeurat() reduced the chunk size using
  # `n_features - 8`. For assays with <= 8 features, the chunk size eventually
  # became zero while the loop condition remained true, so export never
  # finished. Six features reproduces the original HTO failure directly.
  for(n_features in c(6L, 8L, 9L)) {
    cells <- paste0("cell-", seq_len(5L))
    features <- paste0("feature-", seq_len(n_features))
    values <- Matrix::Matrix(
      seq_len(n_features * length(cells)),
      nrow = n_features,
      ncol = length(cells),
      dimnames = list(features, cells),
      sparse = TRUE
    )

    obj <- Seurat::CreateSeuratObject(counts = values)
    sc1meta <- data.table::data.table(cellID = cells)
    filename <- tempfile(fileext = ".h5")
    on.exit(unlink(filename), add = TRUE)

    returned_features <- makeH5fromSeurat(
      obj = obj,
      sc1meta = sc1meta,
      filename = filename,
      gex.assay = "RNA",
      gex.slot = "counts",
      chunkSize = 500L
    )

    expect_identical(returned_features, features)
    expect_gt(file.info(filename)$size, 96)

    h5 <- hdf5r::H5File$new(filename, mode = "r")
    written <- h5[["grp/data"]][, ]
    h5$close_all()

    expect_equal(dim(written), dim(values))
    expect_equal(unname(written), unname(as.matrix(values)))
  }
})

test_that("makeH5fromSeurat writes the final partial chunk correctly", {
  skip_if_not_installed("Seurat")

  # Use a feature count that is not divisible by the chunk size. This verifies
  # that the final partial chunk is written without separate remainder logic.
  n_features <- 12L
  cells <- paste0("cell-", seq_len(4L))
  features <- paste0("feature-", seq_len(n_features))
  values <- Matrix::Matrix(
    seq_len(n_features * length(cells)),
    nrow = n_features,
    ncol = length(cells),
    dimnames = list(features, cells),
    sparse = TRUE
  )

  obj <- Seurat::CreateSeuratObject(counts = values)
  sc1meta <- data.table::data.table(cellID = cells)
  filename <- tempfile(fileext = ".h5")
  on.exit(unlink(filename), add = TRUE)

  makeH5fromSeurat(
    obj = obj,
    sc1meta = sc1meta,
    filename = filename,
    gex.assay = "RNA",
    gex.slot = "counts",
    chunkSize = 5L
  )

  h5 <- hdf5r::H5File$new(filename, mode = "r")
  written <- h5[["grp/data"]][, ]
  h5$close_all()

  expect_equal(dim(written), dim(values))
  expect_equal(unname(written), unname(as.matrix(values)))
})

test_that("makeH5fromSeurat rejects invalid chunk sizes", {
  skip_if_not_installed("Seurat")

  values <- Matrix::Matrix(
    seq_len(12L),
    nrow = 3L,
    ncol = 4L,
    dimnames = list(paste0("feature-", 1:3), paste0("cell-", 1:4)),
    sparse = TRUE
  )
  obj <- Seurat::CreateSeuratObject(counts = values)
  sc1meta <- data.table::data.table(cellID = colnames(values))

  for(chunk_size in c(0, -1, 0.5, NA_real_, Inf)) {
    filename <- tempfile(fileext = ".h5")
    on.exit(unlink(filename), add = TRUE)

    expect_error(
      makeH5fromSeurat(
        obj = obj,
        sc1meta = sc1meta,
        filename = filename,
        gex.assay = "RNA",
        gex.slot = "counts",
        chunkSize = chunk_size
      ),
      "chunkSize must be a single positive integer"
    )

    # Validation happens before HDF5 creation, so invalid input must not leave
    # an empty file behind.
    expect_false(file.exists(filename))
  }
})

test_that("makeH5fromSeurat reports missing assay layers clearly", {
  skip_if_not_installed("Seurat")

  values <- Matrix::Matrix(
    seq_len(12L),
    nrow = 3L,
    ncol = 4L,
    dimnames = list(paste0("feature-", 1:3), paste0("cell-", 1:4)),
    sparse = TRUE
  )
  obj <- Seurat::CreateSeuratObject(counts = values)
  sc1meta <- data.table::data.table(cellID = colnames(values))
  filename <- tempfile(fileext = ".h5")
  on.exit(unlink(filename), add = TRUE)

  expect_error(
    makeH5fromSeurat(
      obj = obj,
      sc1meta = sc1meta,
      filename = filename,
      gex.assay = "RNA",
      gex.slot = "definitely-not-a-layer",
      chunkSize = 500L
    ),
    "(Layer|Slot) 'definitely-not-a-layer' was not found in assay 'RNA'"
  )

  expect_false(file.exists(filename))
})

test_that("public export path supports a small HTO assay without variable features", {
  skip_if_not_installed("Seurat")

  # This is an end-to-end regression for the user-facing workflow that exposed
  # the original bug. It intentionally starts from a minimally processed Seurat
  # object: RNA has a normalized data layer, but FindVariableFeatures() is NOT
  # run. ShinyCell2 should choose sensible default genes and still export a
  # six-feature HTO assay successfully.
  set.seed(1)

  n_cells <- 100L
  cells <- paste0("cell-", seq_len(n_cells))

  rna_counts <- Matrix::Matrix(
    stats::rpois(200L * n_cells, lambda = 1),
    nrow = 200L,
    ncol = n_cells,
    sparse = TRUE
  )
  rownames(rna_counts) <- paste0("gene-", seq_len(200L))
  colnames(rna_counts) <- cells

  obj <- Seurat::CreateSeuratObject(counts = rna_counts, assay = "RNA")
  obj <- Seurat::NormalizeData(
    obj,
    assay = "RNA",
    normalization.method = "LogNormalize",
    verbose = FALSE
  )

  # Six features reproduce the small-assay HDF5 failure.
  hto_counts <- Matrix::Matrix(
    stats::rpois(6L * n_cells, lambda = 2),
    nrow = 6L,
    ncol = n_cells,
    sparse = TRUE
  )
  rownames(hto_counts) <- paste0("HTO-", seq_len(6L))
  colnames(hto_counts) <- cells

  obj[["HTO"]] <- Seurat::CreateAssayObject(counts = hto_counts)
  obj <- Seurat::NormalizeData(
    obj,
    assay = "HTO",
    normalization.method = "CLR",
    margin = 2,
    verbose = FALSE
  )

  # createConfig() requires a dimensional reduction and metadata containing
  # multiple groups. The values themselves are not biologically relevant to
  # this serialization regression test.
  embedding <- matrix(
    stats::rnorm(n_cells * 2L),
    nrow = n_cells,
    ncol = 2L,
    dimnames = list(cells, c("UMAP_1", "UMAP_2"))
  )
  obj[["umap"]] <- Seurat::CreateDimReducObject(
    embeddings = embedding,
    key = "UMAP_",
    assay = "RNA"
  )
  obj$sample <- rep(c("A", "B"), each = n_cells / 2L)
  obj$cluster <- rep(c("C1", "C2"), length.out = n_cells)
  obj <- SeuratObject::JoinLayers(obj)

  expect_length(Seurat::VariableFeatures(obj), 0L)
  expect_equal(nrow(obj[["HTO"]]), 6L)

  output_dir <- tempfile("shinycell2-small-assay-")
  dir.create(output_dir)
  on.exit(unlink(output_dir, recursive = TRUE), add = TRUE)

  conf <- createConfig(obj)

  expect_warning(
    makeShinyFiles(
      obj,
      conf,
      shiny.prefix = "sc1",
      shiny.dir = output_dir
    ),
    "Variable features were not found"
  )

  hto_file <- file.path(output_dir, "sc1assay_HTO.h5")
  expect_true(file.exists(hto_file))
  expect_gt(file.info(hto_file)$size, 96)

  # Do not merely assert that the file became larger. Verify that the HDF5
  # dataset actually contains the six HTO features for all cells.
  h5 <- hdf5r::H5File$new(hto_file, mode = "r")
  written <- h5[["grp/data"]][, ]
  h5$close_all()

  expect_equal(dim(written), c(6L, n_cells))
})
