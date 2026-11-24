test_that("makeH5fromSeurat supports assays smaller than the chunk size", {
  skip_if_not_installed("Seurat")

  # Small feature assays are valid and common in multi-omic single-cell data.
  # For example, an HTO assay may contain only a handful of sample tags.
  #
  # Previously, makeH5fromSeurat() reduced the chunk size using
  # `n_features - 8`. For assays with <= 8 features, the chunk size eventually
  # became zero while the loop condition remained true, so export never
  # finished. Six features reproduces the original HTO failure directly.
  for(n_features in c(1L, 6L, 8L, 9L)) {
    cells <- paste0("cell_", seq_len(5L))
    features <- paste0("feature_", seq_len(n_features))
    values <- matrix(
      seq_len(n_features * length(cells)),
      nrow = n_features,
      dimnames = list(features, cells)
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
    expect_equal(unname(written), unname(values))
  }
})

test_that("makeH5fromSeurat writes the final partial chunk correctly", {
  skip_if_not_installed("Seurat")

  # Use a feature count that is not divisible by the chunk size. This verifies
  # that the final partial chunk is written without separate remainder logic.
  n_features <- 12L
  cells <- paste0("cell_", seq_len(4L))
  features <- paste0("feature_", seq_len(n_features))
  values <- matrix(
    seq_len(n_features * length(cells)),
    nrow = n_features,
    dimnames = list(features, cells)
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
  expect_equal(unname(written), unname(values))
})

test_that("makeH5fromSeurat rejects invalid chunk sizes", {
  skip_if_not_installed("Seurat")

  values <- matrix(
    seq_len(12L),
    nrow = 3L,
    dimnames = list(paste0("feature_", 1:3), paste0("cell_", 1:4))
  )
  obj <- Seurat::CreateSeuratObject(counts = values)
  sc1meta <- data.table::data.table(cellID = colnames(values))

  for(chunk_size in c(0, -1, NA_real_)) {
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
      "chunkSize must be a positive integer"
    )
  }
})
