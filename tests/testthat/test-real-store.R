# Compare against a real AnnData zarr store, if one is given: set
# BPCELLSZARR_TEST_STORE to the path of an AnnData group (e.g. an
# AnnData object nested in a larger store, such as `sample.zarr/tables/table`). The reference is built straight from
# the arrays with Rcppz5 and Matrix, without BPCells.
#
# Real stores are often not in canonical form: 10x-derived tables keep the
# column indices of each row in *descending* order. BPCells' writers sort rows,
# so the comparison goes through write_matrix_dir() as well as the direct read.

store <- Sys.getenv("BPCELLSZARR_TEST_STORE", "")
skip_if(!nzchar(store), "BPCELLSZARR_TEST_STORE is not set")
skip_if_not(dir.exists(store), "BPCELLSZARR_TEST_STORE does not exist")

test_that("a real AnnData store reads the same as a direct reconstruction", {
  attrs <- Rcppz5::z5_attributes(store, "X")
  shape <- attrs$shape
  data <- Rcppz5::z5_read(store, "X/data")
  indices <- Rcppz5::z5_read(store, "X/indices")
  indptr <- Rcppz5::z5_read(store, "X/indptr")

  # triplets, so unsorted indices are fine; the major axis is obs for csr, var for csc
  major <- rep.int(seq_len(length(indptr) - 1), diff(indptr))
  minor <- indices + 1
  reference <- if (attrs[["encoding-type"]] == "csr_matrix") {
    Matrix::sparseMatrix(i = minor, j = major, x = data, dims = c(shape[2], shape[1]))   # var x obs
  } else {
    Matrix::sparseMatrix(i = major, j = minor, x = data, dims = shape) |> Matrix::t()
  }
  reference <- as(reference, "CsparseMatrix")

  mat <- open_matrix_anndata_zarr(store)
  expect_equal(dim(mat), dim(reference))

  # names: var down the rows, obs along the columns, numeric indices as decimal strings;
  # none when obs and var have the same length (it is not clear which is which)
  index_of <- function(axis) {
    v <- Rcppz5::z5_read(store, paste0(axis, "/_index"))
    if (is.numeric(v)) sprintf("%.0f", v) else v
  }
  obs <- index_of("obs")
  var <- index_of("var")
  if (length(obs) != length(var)) {
    expect_identical(colnames(mat), obs)
    expect_identical(rownames(mat), var)
  } else {
    expect_null(colnames(mat))
  }

  bare <- function(m) { m <- as(m, "dgCMatrix"); m@Dimnames <- list(NULL, NULL); m }
  expect_equal(unname(BPCells::colSums(mat)), unname(Matrix::colSums(reference)), tolerance = 1e-5)
  expect_equal(unname(BPCells::rowSums(mat)), unname(Matrix::rowSums(reference)), tolerance = 1e-5)

  dir <- tempfile("real_store_")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  written <- suppressMessages(BPCells::write_matrix_dir(mat, dir))
  expect_equal(bare(written), bare(reference), ignore_attr = TRUE)
})
