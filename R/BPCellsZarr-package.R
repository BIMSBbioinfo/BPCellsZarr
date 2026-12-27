#' @keywords internal
"_PACKAGE"

# The C++ code reads zarr through the C interface of Rcppz5, which is only there
# once Rcppz5 is loaded. Importing from it loads it with BPCellsZarr, also when
# a matrix is read back with readRDS() and used before any Rcppz5:: call.
#' @useDynLib BPCellsZarr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom Rcppz5 z5_info
#' @importFrom methods new setClass setMethod
#' @importClassesFrom BPCells IterableMatrix
#' @importFrom BPCells iterate_matrix matrix_type matrix_inputs short_description
#' @importMethodsFrom BPCells t
NULL
