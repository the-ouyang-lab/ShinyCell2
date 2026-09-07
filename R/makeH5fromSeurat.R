#' Make h5 object from Seurat assay data
#'
#' Make h5 object from Seurat assay data
#'
#' @param obj input Seurat (v3+) object
#' @param sc1meta data.table of cell metadata
#' @param filename filename of output h5 file
#' @param gex.assay assay in Seurat object to use
#' @param gex.slot slot in single-cell assay to use
#' @param chunkSize number of genes written to h5file at any one time
#'
#' @return h5 object
#'
#' @author John F. Ouyang
#'
#' @import data.table hdf5r reticulate
#'
#' @export
makeH5fromSeurat <- function(obj, sc1meta, filename, 
                             gex.assay, gex.slot, chunkSize){
  # Validate the chunk size before creating the output file. In particular,
  # coercing a fractional value such as 0.5 with as.integer() would turn it
  # into zero and later make seq.int() fail with a much less useful message.
  if(length(chunkSize) != 1L || is.na(chunkSize) || !is.finite(chunkSize) ||
     chunkSize < 1 || chunkSize != floor(chunkSize)){
    stop("chunkSize must be a single positive integer", call. = FALSE)
  }
  chunk_size <- as.integer(chunkSize)

  assay <- obj@assays[[gex.assay]]
  if(is.null(assay)){
    stop("Assay '", gex.assay, "' was not found in the Seurat object.",
         call. = FALSE)
  }

  # Resolve the requested matrix before creating the HDF5 file. This ensures
  # invalid assay/layer requests fail cleanly rather than leaving an empty file
  # behind on disk. Use inherits() because an S4 object may have more than one
  # class and comparing class(x) == "Assay5" is therefore fragile.
  if(inherits(assay, "Assay5")){
    available_layers <- names(assay@layers)
    if(!(gex.slot %in% available_layers)){
      stop(
        "Layer '", gex.slot, "' was not found in assay '", gex.assay, "'. ",
        "Available layers: ", paste(available_layers, collapse = ", "), ".",
        call. = FALSE
      )
    }
    gex.matdim = dim(assay@layers[[gex.slot]])
  }else{
    if(!(gex.slot %in% slotNames(assay))){
      stop(
        "Slot '", gex.slot, "' was not found in assay '", gex.assay, "'. ",
        "Available slots: ", paste(slotNames(assay), collapse = ", "), ".",
        call. = FALSE
      )
    }
    gex.matdim = dim(slot(assay, gex.slot))
  }

  n_features <- gex.matdim[1]
  if(n_features < 1){
    stop("Cannot write assay '", gex.assay, "' because it has zero features.",
         call. = FALSE)
  }

  sc1gexpr <- H5File$new(filename, mode = "w")
  sc1gexpr.grp <- sc1gexpr$create_group("grp")
  sc1gexpr.grp.data <- sc1gexpr.grp$create_dataset(
    "data",  dtype = h5types$H5T_NATIVE_FLOAT,
    space = H5S$new("simple", dims = gex.matdim, maxdims = gex.matdim),
    chunk_dims = c(1,gex.matdim[2]))
  # Write the expression matrix to HDF5 in row-wise chunks.
  #
  # An assay can contain fewer features than `chunkSize`. This is common
  # for modalities such as HTO, where an assay may contain only a handful
  # of features. Chunk boundaries therefore have to be calculated from the
  # actual number of features and must not assume a minimum assay size.
  #
  # The previous implementation repeatedly halved the chunk size while it
  # was larger than `n_features - 8`. For assays with <= 8 features, that
  # condition remained true even after the chunk size reached zero, causing
  # an infinite loop after the empty HDF5 file had been created.
  #
  # For every chunk below:
  #   * `start` is the first feature to write.
  #   * `end` is the end of the requested chunk, capped at the final feature.
  #
  # This naturally handles both assays smaller than `chunkSize` and the final
  # partial chunk without separate remainder logic or magic offsets.
  if(inherits(assay, "Assay5")){
    # Seurat v5
    for(start in seq.int(1L, n_features, by = chunk_size)){
      end <- min(start + chunk_size - 1L, n_features)
      rows <- start:end

      sc1gexpr.grp.data[rows, ] <- as.matrix(
        obj[[gex.assay]][gex.slot][rows, sc1meta$cellID])
    }
    gex.rownm = rownames(obj[[gex.assay]][gex.slot])

  } else {
    for(start in seq.int(1L, n_features, by = chunk_size)){
      end <- min(start + chunk_size - 1L, n_features)
      rows <- start:end

      sc1gexpr.grp.data[rows, ] <- as.matrix(
        slot(obj@assays[[gex.assay]], gex.slot)[rows, sc1meta$cellID])
    }
    gex.rownm = rownames(slot(obj@assays[[gex.assay]], gex.slot))
  }
  sc1gexpr$close_all()
  # Output gene names
  return(gex.rownm)
}


