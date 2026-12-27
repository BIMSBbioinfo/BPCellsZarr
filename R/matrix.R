# ============================================================================
# AnnData matrices in zarr (obs x var, CSR / CSC): open_matrix_anndata_zarr()
# ============================================================================

#' Open an AnnData matrix stored in zarr as a BPCells matrix
#'
#' Reads a sparse matrix (`csr_matrix` or `csc_matrix`) from an AnnData zarr
#' store, zarr v2 or v3, without loading it: the result is a BPCells
#' `IterableMatrix` whose data stays in the store and is streamed when the
#' matrix is used. Everything BPCells does with a matrix works on it: delayed
#' transforms, statistics, `BPCells::write_matrix_dir()` to convert it to
#' BPCells' own format, and so on.
#'
#' As with `BPCells::open_matrix_anndata_hdf5()`, the matrix has the features
#' (`var`) as rows and the observations (`obs`) as columns, the transpose of
#' how AnnData presents `X`.
#'
#' The value type follows BPCells' reader for HDF5: unsigned integers up to
#' 32 bits are `uint32_t`, 64-bit unsigned integers `uint64_t`, 64-bit floats
#' and integers `double`, anything else (32-bit floats, signed integers up to
#' 32 bits) `float`. Row and column indices are read as 32-bit and 64-bit
#' unsigned integers; one that does not fit is an error, not a silent wrap.
#'
#' @param path Path of the AnnData zarr store: the group that holds `X`, `obs`
#'   and `var`. For an AnnData object nested in a larger store that is, for example,
#'   `"sample.zarr/tables/table"`.
#' @param group Path of the matrix inside the store: `"X"`, `"layers/counts"`,
#'   and so on.
#' @param buffer_size Number of entries of each array kept in memory while the
#'   matrix is iterated.
#' @return An `IterableMatrix` with `var` as rows and `obs` as columns. Row and
#'   column names are taken from the `var` and `obs` indices when they match
#'   the matrix dimensions.
#' @examples
#' \dontrun{
#' mat <- open_matrix_anndata_zarr("sample.zarr/tables/table")
#' BPCells::colSums(mat)
#' BPCells::write_matrix_dir(mat, "sample_bpcells")
#' }
#' @export
open_matrix_anndata_zarr <- function(path, group = "X", buffer_size = 16384L) {
  if (!is.character(path) || length(path) != 1L || is.na(path)) {
    stop("`path` must be a single string")
  }
  if (!is.character(group) || length(group) != 1L || is.na(group)) {
    stop("`group` must be a single string")
  }
  if (!is.numeric(buffer_size) || length(buffer_size) != 1L || is.na(buffer_size) || buffer_size < 1) {
    stop("`buffer_size` must be a positive number")
  }
  buffer_size <- as.integer(buffer_size)
  path <- normalizePath(path.expand(path), mustWork = FALSE)
  if (!dir.exists(path)) stop("'", path, "' is not a directory")
  group <- gsub("^/+|/+$", "", group)

  info <- anndata_zarr_info(path, group)
  res <- new("AnnDataMatrixZarr",
    path = path, group = group, type = info$type, buffer_size = buffer_size,
    dim = info$dim, dimnames = normalized_dimnames(info$row_names, info$col_names),
    transpose = info$row_major
  )
  # `res` is in the orientation of AnnData (obs x var); BPCells' is var x obs
  t(res)
}

#' Write a BPCells matrix as an AnnData matrix in a zarr store
#'
#' `write_matrix_anndata_zarr()` is the zarr counterpart of
#' `BPCells::write_matrix_anndata_hdf5()`. It writes an `IterableMatrix` (or a
#' `dgCMatrix`) as the sparse matrix `X` of an AnnData store that scanpy,
#' anndata and other AnnData readers open, and returns the matrix opened with
#' [open_matrix_anndata_zarr()]. [write_matrix_zarr()] writes BPCells' own
#' layout instead, which only BPCells reads.
#'
#' As in BPCells, the matrix is transposed on the way: BPCells has the features
#' as rows and the observations (cells) as columns, whereas AnnData's `X` has
#' observations as rows. A matrix in BPCells' orientation is therefore stored
#' as a `csr_matrix` of `n_obs x n_var`, which is the layout it is already in,
#' so nothing is rearranged. A matrix that was transposed with `t()` is stored
#' as a `csc_matrix`. Values keep their type (`uint32`, `float32`, `float64`),
#' row indices are 32-bit integers and the pointers `indptr` 64-bit, as
#' scipy reads them. As in [write_matrix_zarr()] the arrays are written in pieces while
#' the matrix is iterated, and nothing is left behind if writing fails or is
#' interrupted.
#'
#' The store gets what an AnnData object needs besides `X`, if it is not there:
#' `obs` and `var` dataframes holding nothing but the index (the column and row
#' names of the matrix, or `0`, `1`, ... if it has none), and the
#' `encoding-type` of the store itself. Existing `obs` and `var` are kept as they
#' are, and their lengths are checked against the matrix (a warning says so if the
#' names of the matrix are not the index that is there). This is how a matrix is
#' added to the store of an existing AnnData object, for example as
#' `group = "layers/counts"`. Other elements (`obsm`, `uns`, columns of
#' `obs`) are not written. A matrix that replaces `X` has to have the dimensions
#' of the `obs` and `var` that are there: replacing a matrix with one of another
#' shape needs new `obs` and `var`, so write it to a new store.
#'
#' AnnData and SpatialData write, with a store, a copy of the metadata of
#' everything in it ("consolidated metadata": `.zmetadata` for zarr v2, an entry of
#' `zarr.json` for zarr v3), and a reader that trusts it does not see what is added
#' afterwards. Writing a matrix removes it from the store and from the groups above
#' it (see `Rcppz5::z5_drop_consolidated()`); Python's `zarr.consolidate_metadata()`
#' makes it again.
#'
#' @inheritParams write_matrix_zarr
#' @param path Path of the AnnData zarr store: the group that holds `X`, `obs`
#'   and `var`, created if it does not exist. For an AnnData object inside a
#'   larger store that is, for example, `"sample.zarr/tables/table"`.
#' @param group Path of the matrix inside the store: `"X"`, `"layers/counts"`,
#'   and so on. Only a sparse matrix (`csr_matrix`, `csc_matrix`) is replaced by
#'   `overwrite = TRUE`.
#' @return An `IterableMatrix` with the features as rows and the observations as
#'   columns, as [open_matrix_anndata_zarr()] gives it.
#' @seealso [write_matrix_zarr()], `BPCells::write_matrix_anndata_hdf5()`
#' @examples
#' \dontrun{
#' mat <- BPCells::open_matrix_dir("counts_bpcells")
#' mat <- write_matrix_anndata_zarr(mat, "sample.zarr", codec = "zstd")
#' # in Python: anndata.read_zarr("sample.zarr")
#' }
#' @export
write_matrix_anndata_zarr <- function(mat, path, group = "X", chunk_size = 262144L, codec = NULL,
                                      level = NULL, zarr_format = NULL, buffer_size = 16384L,
                                      overwrite = FALSE) {
  mat <- check_writable_matrix(mat)
  type <- matrix_type(mat)
  check_single_string(path, "path")
  check_single_string(group, "group")
  zarr_format <- check_write_options(chunk_size, codec, level, zarr_format, buffer_size, overwrite)

  path <- normalizePath(path.expand(path), mustWork = FALSE)
  group <- zarr_clean_group(group)
  if (!nzchar(group)) stop("`group` must not be empty")
  if (is.null(zarr_format)) zarr_format <- zarr_default_format(path)

  # AnnData has the observations as rows. For BPCells' matrix (observations as
  # columns) that is the transpose, which is the row-major matrix it stores.
  mat <- t(mat)
  n <- dim(mat)
  row_major <- isTRUE(mat@transpose)

  # obs and var that are there have to fit the matrix; the missing ones are written
  pieces <- list(NULL)
  for (axis in c("obs", "var")) {
    k <- if (axis == "obs") 1L else 2L
    existing <- anndata_zarr_index(path, axis)
    if (is.null(existing)) {
      index <- dimnames(mat)[[k]]
      index <- if (is.null(index)) sprintf("%.0f", seq_len(n[k]) - 1) else paste0(index)
      pieces[[length(pieces) + 1L]] <- anndata_dataframe_piece(
        axis, index, path, chunk_size, codec, level, zarr_format
      )
    } else if (existing$length != n[k]) {
      stop(
        "'", axis, "' in '", path, "' has ", existing$length, " entries, but the matrix has ", n[k], " ",
        if (axis == "obs") "observations (columns)" else "features (rows)", ". ",
        "Write the matrix to a new store, or to one whose ", axis, " matches.",
        call. = FALSE
      )
    } else {
      # the index in the store is kept; say so if the matrix has other names
      given <- dimnames(mat)[[k]]
      if (!is.null(given) &&
          !identical(paste0(given), index_names(Rcppz5::z5_read(path, existing$key), existing$key))) {
        warning(
          "the ", if (axis == "obs") "column" else "row", " names of the matrix are not the index of '", axis,
          "' in '", path, "'. The index in the store is kept, so the names of the matrix are not stored.",
          call. = FALSE
        )
      }
    }
  }

  write <- function(tmp_group) {
    zarr_write_matrix_cpp(
      iterate_matrix(mat), path, tmp_group, type, row_major, TRUE,
      as.numeric(chunk_size), if (is.null(codec)) "" else codec,
      if (is.null(level)) 0L else as.integer(level), zarr_format,
      as.numeric(buffer_size)
    )
    # last, so that a group without it is recognised as unfinished
    Rcppz5::z5_set_attributes(path, tmp_group, list(
      "encoding-type" = if (row_major) "csr_matrix" else "csc_matrix",
      "encoding-version" = "0.1.0",
      shape = I(as.numeric(n))
    ))
  }
  pieces[[1]] <- list(group = group, write = write)

  # the store is an AnnData object, and the groups on the way to `group` are
  # dicts (as `layers` is), unless they are there already
  ancestors <- if (grepl("/", group)) {
    Reduce(file.path, strsplit(dirname(group), "/")[[1]], accumulate = TRUE)
  } else {
    character(0)
  }
  new_ancestors <- ancestors[!dir.exists(file.path(path, ancestors))]
  finish <- function() {
    has_type <- function(key) {
      !is.null(tryCatch(Rcppz5::z5_attributes(path, key)[["encoding-type"]], error = function(e) NULL))
    }
    if (!has_type("")) {
      Rcppz5::z5_set_attributes(path, "", list("encoding-type" = "anndata", "encoding-version" = "0.1.0"))
    }
    for (key in new_ancestors) {
      if (!has_type(key)) {
        Rcppz5::z5_set_attributes(path, key, list("encoding-type" = "dict", "encoding-version" = "0.1.0"))
      }
    }
    # AnnData and SpatialData write a copy of the metadata of everything in the
    # store (zarr v3 inside `zarr.json`), which would not list this matrix: readers
    # that use it would not see it
    drop_consolidated_metadata(path)
  }

  zarr_write_group(
    path, pieces, zarr_format, overwrite, is_anndata_matrix_group,
    "a sparse AnnData matrix", finish = finish
  )
  open_matrix_anndata_zarr(path, group, buffer_size = buffer_size)
}

# A piece for zarr_write_group(): an obs or var dataframe that holds an index
# and nothing else
anndata_dataframe_piece <- function(group, index, path, chunk_size, codec, level, zarr_format) {
  force(index)
  list(
    group = group,
    write = function(tmp_group) {
      write_anndata_dataframe(index, path, tmp_group, chunk_size, codec, level, zarr_format)
    }
  )
}

# The group of a dataframe with the string array `_index` in it (see the AnnData
# file format, dataframe 0.2.0)
write_anndata_dataframe <- function(index, path, tmp_group, chunk_size, codec, level, zarr_format) {
  Rcppz5::z5_create_group(path, tmp_group, zarr_format = zarr_format)
  Rcppz5::z5_write(
    index, path, zarr_child(tmp_group, "_index"),
    chunks = max(1, min(chunk_size, length(index))), dtype = "string",
    zarr_format = zarr_format, codec = codec, level = level,
    attributes = list("encoding-type" = "string-array", "encoding-version" = "0.2.0")
  )
  Rcppz5::z5_set_attributes(path, tmp_group, list(
    "encoding-type" = "dataframe", "encoding-version" = "0.2.0",
    "_index" = "_index", "column-order" = I(character(0))
  ))
}

# Is `group` a sparse matrix of AnnData's? Looks at the `encoding-type` attribute
# and the `indptr` array, not at the data.
is_anndata_matrix_group <- function(path, group) {
  encoding <- tryCatch(Rcppz5::z5_attributes(path, group)[["encoding-type"]], error = function(e) NULL)
  is.character(encoding) && length(encoding) == 1L && encoding %in% c("csr_matrix", "csc_matrix") &&
    !is.null(zarr_array_length(path, zarr_child(group, "indptr")))
}

setClass("AnnDataMatrixZarr",
  contains = "IterableMatrix",
  slots = c(
    path = "character",
    group = "character",
    type = "character",
    buffer_size = "integer"
  ),
  prototype = list(
    path = character(0),
    group = "X",
    type = character(0),
    buffer_size = integer(0)
  )
)

setMethod("matrix_type", "AnnDataMatrixZarr", function(x) x@type)
# The matrix has no BPCells matrices inside it. The default method looks for a
# `matrix` slot and fails without one, and t() calls it.
setMethod("matrix_inputs", "AnnDataMatrixZarr", function(x) list())
setMethod("iterate_matrix", "AnnDataMatrixZarr", function(x) {
  # the loader reads the matrix as it is stored, column-major; `x` may be its
  # transpose, and its names are those of the dimensions as seen by the loader.
  if (x@transpose) x <- t(x)
  dn <- denormalize_dimnames(x@dimnames)
  zarr_csc_loader_cpp(
    x@path, x@group, x@type, x@dim[1], dn[[1]], dn[[2]],
    x@buffer_size, min(1024L, x@buffer_size),
    "indices", "data", "indptr"
  )
})
setMethod("short_description", "AnnDataMatrixZarr", function(x) {
  sprintf("AnnData zarr matrix in store %s, group %s", x@path, x@group)
})

# BPCells' type of the values of an array with this zarr dtype, as BPCells
# chooses it for HDF5 AnnData matrices
zarr_matrix_type <- function(dtype) {
  if (dtype %in% c("uint8", "uint16", "uint32")) return("uint32_t")
  if (dtype == "uint64") return("uint64_t")
  if (dtype %in% c("float64", "int64")) return("double")
  if (dtype %in% c("float32", "int8", "int16", "int32")) return("float")
  stop("Unsupported data type '", dtype, "' for the values of a matrix")
}

# The names in the index of `obs` or `var`, with their length; NULL if the
# store has no such dataframe
anndata_zarr_index <- function(path, axis) {
  if (!dir.exists(file.path(path, axis))) return(NULL)
  if (!is.null(zarr_array_length(path, axis))) {
    stop("'", axis, "' is stored in the legacy AnnData format (a single array), which is not supported")
  }
  index <- Rcppz5::z5_attributes(path, axis)[["_index"]]
  if (!is.character(index) || length(index) != 1L) index <- "_index"
  key <- zarr_child(axis, index)
  length <- zarr_array_length(path, key)
  # Newer AnnData writes an index of pandas' nullable strings as a group with a
  # `values` array (and a `mask` of missing entries). An index cannot have
  # missing entries, so the values are the names and the mask is not read.
  if (is.null(length) && dir.exists(file.path(path, key))) {
    encoding <- tryCatch(Rcppz5::z5_attributes(path, key)[["encoding-type"]], error = function(e) NULL)
    if (identical(encoding, "nullable-string-array")) {
      key <- zarr_child(key, "values")
      length <- zarr_array_length(path, key)
    }
  }
  if (is.null(length) || length(length) != 1L) {
    stop("could not find the 1D index '", index, "' of '", axis, "'")
  }
  list(key = key, length = length)
}

# The values of an obs / var index as names: plain character vectors.
#
# AnnData allows a numeric index (some real tables have an int64
# obs index); anndata turns it into strings, and so do we, in decimal notation
# (as.character(100000) is "1e+05").
#
# The result must be an ordinary character vector, never a deferred conversion:
# BPCells reads names on its worker thread, and R builds the elements of a
# lazily converted vector (as.character() of numbers, or Rcpp's coercion of a
# numeric vector) on first access, which allocates R memory off the main thread.
index_names <- function(x, key) {
  if (is.character(x)) {
    if (anyNA(x)) stop("the index '", key, "' has missing values")
    out <- paste0(x)
  } else if (is.numeric(x)) {
    if (anyNA(x)) stop("the index '", key, "' has missing values")
    out <- if (all(is.finite(x) & x == round(x))) sprintf("%.0f", x) else paste0(as.character(x))
  } else {
    stop("the index '", key, "' holds neither strings nor numbers")
  }
  if (anyNA(out)) stop("the index '", key, "' has missing values")
  out
}

# Dimensions, orientation, value type and names of the sparse matrix in `group`
anndata_zarr_info <- function(path, group) {
  if (nzchar(group) && !dir.exists(file.path(path, group))) {
    stop("'", group, "' does not exist in the store '", path, "'")
  }
  if (!is.null(zarr_array_length(path, group))) {
    stop(
      "'", group, "' is a dense array. BPCellsZarr reads sparse AnnData matrices ",
      "(csr_matrix and csc_matrix) so far."
    )
  }

  attrs <- Rcppz5::z5_attributes(path, group)
  encoding <- attrs[["encoding-type"]]
  if (is.null(encoding)) {
    stop("Could not detect the matrix encoding-type of '", group, "': is it an AnnData sparse matrix?")
  }
  if (!encoding %in% c("csr_matrix", "csc_matrix")) {
    stop("Unsupported matrix encoding: ", encoding)
  }
  shape <- attrs[["shape"]]
  if (!is.numeric(shape) || length(shape) != 2L) {
    stop("'", group, "' has a `shape` attribute that is not two numbers")
  }
  shape <- as.numeric(shape)
  row_major <- encoding == "csr_matrix"

  for (array in c("data", "indices", "indptr")) {
    if (is.null(zarr_array_length(path, zarr_child(group, array)))) {
      stop("'", group, "' has no array '", array, "'")
    }
  }
  n_major <- if (row_major) shape[1] else shape[2]
  indptr_length <- zarr_array_length(path, zarr_child(group, "indptr"))
  if (indptr_length != n_major + 1) {
    stop(
      "'", group, "/indptr' has ", indptr_length, " entries, but a ", encoding,
      " of shape ", shape[1], " x ", shape[2], " needs ", n_major + 1
    )
  }
  data_length <- zarr_array_length(path, zarr_child(group, "data"))
  if (data_length != zarr_array_length(path, zarr_child(group, "indices"))) {
    stop("'", group, "/data' and '", group, "/indices' have different lengths")
  }
  type <- zarr_matrix_type(Rcppz5::z5_info(path, zarr_child(group, "data"))$dtype)

  # Names: match the obs and var indices to the dimensions by length. If they
  # have the same length it is not clear which is which, so (as BPCells does
  # for HDF5) no names are inferred.
  obs <- anndata_zarr_index(path, "obs")
  var <- anndata_zarr_index(path, "var")
  names_for <- function(extent) {
    if (is.null(obs) || is.null(var) || obs$length == var$length) return(NULL)
    index <- if (obs$length == extent) obs else if (var$length == extent) var else NULL
    if (is.null(index)) return(NULL)
    index_names(Rcppz5::z5_read(path, index$key), index$key)
  }

  list(
    dim = shape, row_major = row_major, type = type,
    row_names = names_for(shape[1]), col_names = names_for(shape[2])
  )
}


# ============================================================================
# BPCells' own layout in zarr: write_matrix_zarr(), open_matrix_zarr()
# ============================================================================

#' Write a BPCells matrix to a zarr store, and open it again
#'
#' `write_matrix_zarr()` is the zarr counterpart of `BPCells::write_matrix_hdf5()`:
#' it writes an `IterableMatrix` (or a `dgCMatrix`) into a group of a zarr store
#' and returns the matrix opened from there, so that the result can replace the
#' input. `open_matrix_zarr()` opens a matrix that was written this way.
#'
#' The matrix is stored in BPCells' own layout for an unpacked matrix, the one
#' `write_matrix_hdf5(compress = FALSE)` and `write_matrix_dir(compress = FALSE)`
#' use: the arrays `index` (row indices), `val`, `idxptr`, `shape`, `row_names`,
#' `col_names` and `storage_order`, and a `version` attribute on the group. The
#' arrays are written in pieces while the matrix is iterated, so the matrix is
#' never held in memory, and a transposed matrix is written as the row-major
#' matrix it is. BPCells' bit-packed layout (`compress = TRUE`) is not written:
#' packing needs code that exists only inside BPCells, and zarr compresses its
#' chunks anyway. A packed matrix cannot be opened either, and gives an error
#' that says so.
#'
#' Writing never leaves a half-written matrix behind. The matrix is first written
#' to a temporary group next to the target and moved into place when it is
#' complete; if writing fails or is interrupted, the temporary group is removed
#' and an existing matrix is kept. This also makes `overwrite = TRUE` safe when
#' the matrix that is written reads from the group that is replaced. Only a group
#' that holds a matrix written by BPCells is replaced: anything else is an error.
#'
#' @section Chunks and codecs:
#' Zarr stores every array in chunks, and each chunk is a file. BPCells' own
#' default for HDF5 chunks, 1024 elements, makes a zarr matrix slow to read (many
#' small files); `chunk_size = 262144` elements is the default here. The codec
#' decides how chunks are compressed: `NULL` is zlib for zarr v2 and gzip for v3,
#' which every zarr reader has. `"zstd"` and `"blosc"` are several times faster
#' to write and read, and smaller for integer indices, but only readers that
#' have the codec (and an Rcppz5 compiled with it, see `Rcppz5::z5_codecs()`) can
#' open the store. See `Rcppz5::z5_write()` for the codecs.
#'
#' @param mat An `IterableMatrix` of type `uint32_t`, `float` or `double`, or a
#'   `dgCMatrix`.
#' @param path Path of the zarr store. It is created if it does not exist.
#' @param group Path of the group in the store that holds the matrix, such as
#'   `"counts"` or `"assays/Xenium/counts"`. It must not be empty.
#' @param chunk_size Number of elements of each chunk of the large arrays.
#' @param codec Compression of the chunks: `NULL` for the default of the zarr
#'   version, or one of `"raw"` (none), `"zlib"`, `"gzip"`, `"blosc"`, `"zstd"`,
#'   `"bzip2"` (and with `zarr_format = 3` also `"lz4"` and `"xz"`).
#' @param level Compression level of the codec; `NULL` for its default.
#' @param zarr_format 2 or 3. A store holds one version, so this has to be the
#'   version of a store that exists; `NULL`, the default, is the version of the
#'   store if there is one, and 2 for a new store.
#' @param buffer_size For `write_matrix_zarr()`, the number of elements collected
#'   before they are handed to the writer. For both functions the result keeps
#'   `buffer_size` entries of each array in memory while the matrix is iterated.
#' @param overwrite Replace the matrix in `group` if there is one.
#' @return An `IterableMatrix` that reads the matrix from the store.
#' @seealso [open_matrix_anndata_zarr()] for AnnData stores, `BPCells::write_matrix_hdf5()`
#' @examples
#' \dontrun{
#' mat <- BPCells::open_matrix_dir("counts_bpcells")
#' mat <- write_matrix_zarr(mat, "sample.zarr", "counts")
#' BPCells::colSums(mat)
#'
#' # the same group again, after a change
#' mat <- write_matrix_zarr(mat * 2, "sample.zarr", "counts", overwrite = TRUE)
#' }
#' @export
write_matrix_zarr <- function(mat, path, group, chunk_size = 262144L, codec = NULL, level = NULL,
                              zarr_format = NULL, buffer_size = 16384L, overwrite = FALSE) {
  mat <- check_writable_matrix(mat)
  type <- matrix_type(mat)
  check_single_string(path, "path")
  check_single_string(group, "group")
  zarr_format <- check_write_options(chunk_size, codec, level, zarr_format, buffer_size, overwrite)

  path <- normalizePath(path.expand(path), mustWork = FALSE)
  group <- zarr_clean_group(group)
  if (!nzchar(group)) stop("`group` must not be empty")
  if (is.null(zarr_format)) zarr_format <- zarr_default_format(path)

  write <- function(tmp_group) {
    zarr_write_matrix_cpp(
      iterate_matrix(mat), path, tmp_group, type, isTRUE(mat@transpose), FALSE,
      as.numeric(chunk_size), if (is.null(codec)) "" else codec,
      if (is.null(level)) 0L else as.integer(level), zarr_format,
      as.numeric(buffer_size)
    )
  }
  zarr_write_group(
    path, list(list(group = group, write = write)), zarr_format, overwrite,
    is_zarr_matrix_group, "a matrix written by BPCells"
  )
  open_matrix_zarr(path, group, buffer_size = buffer_size)
}

#' @rdname write_matrix_zarr
#' @export
open_matrix_zarr <- function(path, group, buffer_size = 16384L) {
  check_single_string(path, "path")
  check_single_string(group, "group")
  check_positive_number(buffer_size, "buffer_size")
  path <- normalizePath(path.expand(path), mustWork = FALSE)
  if (!dir.exists(path)) stop("'", path, "' is not a directory")
  group <- zarr_clean_group(group)

  info <- zarr_matrix_info(path, group)
  methods::new("MatrixZarr",
    path = path, group = group, type = info$type, buffer_size = as.integer(buffer_size),
    dim = info$dim, dimnames = normalized_dimnames(info$row_names, info$col_names),
    transpose = info$row_major
  )
}

setClass("MatrixZarr",
  contains = "IterableMatrix",
  slots = c(
    path = "character",
    group = "character",
    type = "character",
    buffer_size = "integer"
  ),
  prototype = list(
    path = character(0),
    group = "",
    type = character(0),
    buffer_size = integer(0)
  )
)

setMethod("matrix_type", "MatrixZarr", function(x) x@type)
setMethod("matrix_inputs", "MatrixZarr", function(x) list())
setMethod("iterate_matrix", "MatrixZarr", function(x) {
  # The loader reads the matrix as it is stored, column-major. A matrix that was
  # written row-major is the transpose of that, with `dim` and `dimnames` of the
  # transpose; undo that here, so that `nrow()` is the number of rows stored.
  if (x@transpose) x <- t(x)
  dn <- denormalize_dimnames(x@dimnames)
  zarr_csc_loader_cpp(
    x@path, x@group, x@type, x@dim[1], dn[[1]], dn[[2]],
    x@buffer_size, min(1024L, x@buffer_size),
    "index", "val", "idxptr"
  )
})
setMethod("short_description", "MatrixZarr", function(x) {
  sprintf("Zarr matrix in store %s, group %s", x@path, x@group)
})

# The BPCells type of the values of a matrix with this version string, and
# whether it is bit-packed
zarr_matrix_version <- function(version) {
  m <- regmatches(version, regexec("^(un)?packed-(uint|ulong|float|double)-matrix-v([0-9]+)$", version))[[1]]
  if (length(m) == 0L) return(NULL)
  list(
    packed = m[2] != "un",
    type = c(uint = "uint32_t", ulong = "uint64_t", float = "float", double = "double")[[m[3]]],
    version = as.integer(m[4])
  )
}

# Is `group` a matrix in BPCells' layout? Looks at the group's `version`
# attribute and its `idxptr` array, not at the data.
is_zarr_matrix_group <- function(path, group) {
  version <- tryCatch(Rcppz5::z5_attributes(path, group)[["version"]], error = function(e) NULL)
  is.character(version) && length(version) == 1L && !is.null(zarr_matrix_version(version)) &&
    !is.null(zarr_array_length(path, zarr_child(group, "idxptr")))
}

# dimensions, orientation, type and names of the matrix in `group`
zarr_matrix_info <- function(path, group) {
  if (nzchar(group) && !dir.exists(file.path(path, group))) {
    stop("'", group, "' does not exist in the store '", path, "'")
  }
  attrs <- tryCatch(Rcppz5::z5_attributes(path, group), error = function(e) {
    stop("'", group, "' in '", path, "' is not a zarr group: ", conditionMessage(e), call. = FALSE)
  })
  version <- attrs[["version"]]
  if (is.null(version)) {
    stop(
      "'", group, "' has no `version` attribute, so it does not hold a matrix written by ",
      "write_matrix_zarr() or BPCells (an AnnData matrix is opened with open_matrix_anndata_zarr())"
    )
  }
  info <- if (is.character(version) && length(version) == 1L) zarr_matrix_version(version) else NULL
  if (is.null(info)) stop("'", group, "' has an unknown matrix version: ", paste(format(version), collapse = " "))
  if (info$packed) {
    stop(
      "'", group, "' holds a bit-packed matrix (", version, "), which BPCellsZarr cannot read: ",
      "it reads and writes unpacked matrices only"
    )
  }

  for (array in c("index", "val", "idxptr", "shape", "row_names", "col_names", "storage_order")) {
    if (is.null(zarr_array_length(path, zarr_child(group, array)))) {
      stop("'", group, "' has no array '", array, "'")
    }
  }
  storage_order <- Rcppz5::z5_read(path, zarr_child(group, "storage_order"))
  if (!identical(storage_order, "row") && !identical(storage_order, "col")) {
    stop("'", group, "/storage_order' must be \"row\" or \"col\"")
  }
  row_major <- identical(storage_order, "row")
  shape <- as.numeric(Rcppz5::z5_read(path, zarr_child(group, "shape")))
  if (length(shape) != 2L) stop("'", group, "/shape' must have two entries")

  # `shape` is that of the matrix as it is seen (rows, columns). The columns of
  # the stored column-major matrix are the rows of a row-major one.
  stored_cols <- if (row_major) shape[1] else shape[2]
  idxptr_length <- zarr_array_length(path, zarr_child(group, "idxptr"))
  if (idxptr_length != stored_cols + 1) {
    stop(
      "'", group, "/idxptr' has ", idxptr_length, " entries, but a matrix of shape ",
      shape[1], " x ", shape[2], " stored ", storage_order, "-major needs ", stored_cols + 1
    )
  }
  if (zarr_array_length(path, zarr_child(group, "index")) != zarr_array_length(path, zarr_child(group, "val"))) {
    stop("'", group, "/index' and '", group, "/val' have different lengths")
  }

  names_of <- function(array, extent) {
    x <- paste0(Rcppz5::z5_read(path, zarr_child(group, array)))
    if (length(x) != 0L && length(x) != extent) {
      stop("'", group, "/", array, "' has ", length(x), " names for ", extent, " entries")
    }
    x
  }
  list(
    dim = shape, row_major = row_major, type = info$type,
    row_names = names_of("row_names", shape[1]), col_names = names_of("col_names", shape[2])
  )
}
