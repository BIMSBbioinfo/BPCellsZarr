#' @keywords internal
"_PACKAGE"

#' @useDynLib BPCellsZarr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom methods new setClass setMethod
#' @importClassesFrom BPCells IterableMatrix
#' @importFrom BPCells iterate_matrix matrix_type matrix_inputs short_description
#' @importMethodsFrom BPCells t
NULL
