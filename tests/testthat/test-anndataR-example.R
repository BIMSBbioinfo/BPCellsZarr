# The zarr v3 example that ships with the anndataR package: written by the
# Python anndata/zarr stack, so unlike the fixtures it was not made by us.
# It stores its index as a nullable string array, and has sparse CSR and CSC
# matrices next to dense ones.

skip_if_not_installed("anndataR")
zip <- system.file("extdata", "example_v3.zarr.zip", package = "anndataR")
skip_if(!nzchar(zip), "anndataR has no example_v3.zarr.zip")

exdir <- tempfile("anndataR_example_")
dir.create(exdir)
utils::unzip(zip, exdir = exdir)
store <- file.path(exdir, "example_v3.zarr")

# the AnnData is 50 cells x 100 genes; the matrix is genes x cells
dense_counts <- t(Rcppz5::z5_read(store, "layers/dense_counts"))

test_that("anndataR's example_v3.zarr opens, with names from its nullable string index", {
  mat <- open_matrix_anndata_zarr(store)
  expect_s4_class(mat, "IterableMatrix")
  expect_equal(dim(mat), c(100, 50))
  expect_identical(BPCells::matrix_type(mat), "float")
  expect_identical(rownames(mat), sprintf("Gene%03d", 0:99))
  expect_identical(colnames(mat), sprintf("Cell%03d", 0:49))
})

test_that("X equals a reconstruction from its own three arrays", {
  indices <- Rcppz5::z5_read(store, "X/indices")
  indptr <- Rcppz5::z5_read(store, "X/indptr")
  data <- Rcppz5::z5_read(store, "X/data")
  reference <- Matrix::sparseMatrix(
    i = indices + 1, j = rep.int(seq_len(length(indptr) - 1), diff(indptr)), x = data, dims = c(100, 50)
  )
  got <- as(open_matrix_anndata_zarr(store), "dgCMatrix")
  expect_equal(unname(as.matrix(got)), unname(as.matrix(reference)), tolerance = 1e-6)
})

test_that("a CSR layer and a CSC layer both equal the dense layer stored next to them", {
  for (group in c("layers/counts", "layers/csc_counts")) {
    mat <- open_matrix_anndata_zarr(store, group = group)
    expect_equal(unname(as.matrix(as(mat, "dgCMatrix"))), unname(dense_counts), tolerance = 1e-6, info = group)
  }
  expect_identical(BPCells::storage_order(open_matrix_anndata_zarr(store, group = "layers/counts")), "col")
  expect_identical(BPCells::storage_order(open_matrix_anndata_zarr(store, group = "layers/csc_counts")), "row")
})

test_that("the dense layers are a clear error", {
  expect_error(open_matrix_anndata_zarr(store, group = "layers/dense_counts"), "dense array")
})
