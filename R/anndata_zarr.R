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
    dim = info$dim, dimnames = list(info$row_names, info$col_names),
    transpose = info$row_major
  )
  # `res` is in the orientation of AnnData (obs x var); BPCells' is var x obs
  t(res)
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
  # The names go to BPCells as they are (NULL for none): it checks and copies them.
  if (x@transpose) x <- t(x)
  zarr_csc_loader_cpp(
    x@path, x@group, x@type, x@dim[1], x@dimnames[[1]], x@dimnames[[2]],
    x@buffer_size, min(1024L, x@buffer_size)
  )
})
setMethod("short_description", "AnnDataMatrixZarr", function(x) {
  sprintf("AnnData zarr matrix in store %s, group %s", x@path, x@group)
})

# The path of `name` within the group `group`, where "" is the store itself
zarr_child <- function(group, name) {
  if (nzchar(group)) paste0(group, "/", name) else name
}

# BPCells' type of the values of an array with this zarr dtype, as BPCells
# chooses it for HDF5 AnnData matrices
zarr_matrix_type <- function(dtype) {
  if (dtype %in% c("uint8", "uint16", "uint32")) return("uint32_t")
  if (dtype == "uint64") return("uint64_t")
  if (dtype %in% c("float64", "int64")) return("double")
  if (dtype %in% c("float32", "int8", "int16", "int32")) return("float")
  stop("Unsupported data type '", dtype, "' for the values of a matrix")
}

# The length of the array `key`, or NULL if there is none
zarr_array_length <- function(path, key) {
  info <- tryCatch(Rcppz5::z5_info(path, key), error = function(e) NULL)
  if (is.null(info)) NULL else info$shape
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
    names <- index_names(Rcppz5::z5_read(path, index$key), index$key)
    if (length(names)) names else NULL   # BPCells' convention: NULL, not character(0)
  }

  list(
    dim = shape, row_major = row_major, type = type,
    row_names = names_for(shape[1]), col_names = names_for(shape[2])
  )
}
