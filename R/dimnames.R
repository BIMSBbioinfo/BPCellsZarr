# Copies of two helpers from BPCells (R/matrix.R), which does not export them.
# BPCells keeps NULL in a matrix's `dimnames` slot for "no names" and passes
# 0-length character vectors to its C++ code, so a matrix built here has to
# follow the same convention.

# Set dimnames to NULL instead of 0-length character vectors
normalized_dimnames <- function(row_names, col_names) {
  list(
    if (length(row_names) == 0) NULL else row_names,
    if (length(col_names) == 0) NULL else col_names
  )
}

denormalize_dimnames <- function(dimnames) {
  if (is.null(dimnames[[1]])) dimnames[[1]] <- character(0)
  if (is.null(dimnames[[2]])) dimnames[[2]] <- character(0)
  dimnames
}
