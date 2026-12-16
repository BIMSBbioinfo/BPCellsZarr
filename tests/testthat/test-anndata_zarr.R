# open_matrix_anndata_zarr(): AnnData sparse matrices in zarr stores as BPCells
# matrices. The matrix has var as rows and obs as columns, as in BPCells' HDF5
# reader, so the reference is the transpose of the AnnData X.

library(BPCells)

as_dgc <- function(mat) as(mat, "dgCMatrix")
expected <- function(m, names = TRUE) {
  e <- as(Matrix::t(m), "CsparseMatrix")
  if (!names) e@Dimnames <- list(NULL, NULL)
  e
}

test_that("csc and csr matrices, zarr v2 and v3, read back identically", {
  m <- random_anndata_matrix()
  for (format in c("csc", "csr")) {
    for (version in c(2, 3)) {
      store <- new_store(paste("basic", format, version))
      write_anndata_zarr(store, m, format, version = version, names = version == 2)
      mat <- open_matrix_anndata_zarr(store)
      expect_s4_class(mat, "IterableMatrix")
      expect_equal(dim(mat), c(ncol(m), nrow(m)))
      expect_equal(as_dgc(mat), expected(m, names = version == 2), ignore_attr = TRUE)
      if (version == 2) {
        expect_identical(rownames(mat), colnames(m))
        expect_identical(colnames(mat), rownames(m))
      } else {
        expect_null(rownames(mat))
        expect_null(colnames(mat))
      }
    }
  }
})

test_that("storage order follows the encoding and the matrix keeps BPCells' orientation", {
  m <- random_anndata_matrix()
  csr <- new_store("order_csr")
  write_anndata_zarr(csr, m, "csr")
  expect_identical(BPCells::storage_order(open_matrix_anndata_zarr(csr)), "col")
  csc <- new_store("order_csc")
  write_anndata_zarr(csc, m, "csc")
  expect_identical(BPCells::storage_order(open_matrix_anndata_zarr(csc)), "row")
})

test_that("chunk sizes smaller and larger than the read size give the same matrix", {
  m <- random_anndata_matrix(40, 30, 0.4)
  for (chunks in c(1, 3, 7, 64, 100000)) {
    store <- new_store(paste("chunks", chunks))
    write_anndata_zarr(store, m, "csr", chunks = chunks, zlib = chunks %% 2 == 1)
    expect_equal(as_dgc(open_matrix_anndata_zarr(store)), expected(m), ignore_attr = TRUE)
  }
  store <- new_store("buffers")
  write_anndata_zarr(store, m, "csc", chunks = 9)
  for (buffer_size in c(1L, 7L, 64L, 16384L)) {
    expect_equal(as_dgc(open_matrix_anndata_zarr(store, buffer_size = buffer_size)), expected(m),
                 ignore_attr = TRUE)
  }
})

test_that("the value type follows the stored dtype as in BPCells' HDF5 reader", {
  m <- random_anndata_matrix(counts = TRUE)
  cases <- list(
    list("<f4", "float"), list("<f8", "double"), list("<i4", "float"),
    list("<u4", "uint32_t"), list("|u1", "uint32_t"), list("<i8", "double")
  )
  for (case in cases) {
    store <- new_store(paste("type", sub("[<|]", "", case[[1]])))
    write_anndata_zarr(store, m, "csc", data_dtype = case[[1]])
    mat <- open_matrix_anndata_zarr(store)
    expect_identical(matrix_type(mat), case[[2]], info = case[[1]])
    expect_equal(as_dgc(mat), expected(m), ignore_attr = TRUE)
  }
})

test_that("64-bit indices and index pointers are read, and ones that do not fit are errors", {
  m <- random_anndata_matrix()
  store <- new_store("int64")
  write_anndata_zarr(store, m, "csc", index_dtype = "<i8", indptr_dtype = "<i8")
  expect_equal(as_dgc(open_matrix_anndata_zarr(store)), expected(m), ignore_attr = TRUE)

  # a row index that does not fit in 32 bits must not wrap around
  bad <- new_store("int64_overflow")
  write_anndata_zarr(bad, m, "csc", index_dtype = "<i8", indptr_dtype = "<i8")
  unlink(file.path(bad, "X", "indices"), recursive = TRUE)
  write_array_v2(file.path(bad, "X", "indices"), c(2^33 + 1, m@i[-1]), "<i8", chunks = 5)
  expect_error(as_dgc(open_matrix_anndata_zarr(bad)), "does not fit")
})

test_that("names are matched to dimensions by length, and not inferred when ambiguous", {
  m <- random_anndata_matrix(20, 12)
  store <- new_store("names_ok")
  write_anndata_zarr(store, m, "csr")
  mat <- open_matrix_anndata_zarr(store)
  expect_identical(rownames(mat), paste0("gène_", 1:12))   # UTF-8 survives
  expect_identical(colnames(mat), paste0("cell_", 1:20))

  # as many cells as genes: ambiguous, so no names
  sq <- random_anndata_matrix(10, 10)
  store <- new_store("names_ambiguous")
  write_anndata_zarr(store, sq, "csc")
  mat <- open_matrix_anndata_zarr(store)
  expect_null(rownames(mat))
  expect_null(colnames(mat))
  expect_equal(as_dgc(mat), expected(sq, names = FALSE), ignore_attr = TRUE)

  # no obs / var at all
  store <- new_store("names_none")
  write_anndata_zarr(store, m, "csc", names = FALSE)
  expect_null(rownames(open_matrix_anndata_zarr(store)))
})

test_that("indices stored as nullable string arrays (a values/mask group) give names", {
  m <- random_anndata_matrix(12, 5)
  store <- new_store("nullable_index")
  write_anndata_zarr(store, m, "csr")
  write_nullable_index(store, "obs", rownames(m))
  write_nullable_index(store, "var", colnames(m))
  mat <- open_matrix_anndata_zarr(store)
  expect_identical(colnames(mat), rownames(m))
  expect_identical(rownames(mat), colnames(m))
  expect_equal(as_dgc(mat), expected(m), ignore_attr = TRUE)
})

test_that("a numeric obs index (as in some real tables) gives decimal names", {
  m <- random_anndata_matrix(12, 5)
  store <- new_store("numeric_index")
  write_anndata_zarr(store, m, "csr")
  # replace the obs index by int64 numbers, including ones that R would print in scientific form
  obs_index <- c(0, 7, 99999, 100000, 100001, 2^31, 123456789012, 4, 5, 6, 8, 1e6)
  unlink(file.path(store, "obs", "_index"), recursive = TRUE)
  write_array_v2(file.path(store, "obs", "_index"), obs_index, "<i8", chunks = 5)
  mat <- open_matrix_anndata_zarr(store)
  expect_identical(colnames(mat), sprintf("%.0f", obs_index))
  expect_true("100000" %in% colnames(mat))
  expect_false("1e+05" %in% colnames(mat))
  expect_identical(rownames(mat), colnames(m))
  dense <- as_dgc(mat)
  expect_identical(colnames(dense), sprintf("%.0f", obs_index))
  expect_identical(rownames(dense), colnames(m))
  dimnames(dense) <- NULL
  expect_equal(dense, expected(m, names = FALSE), ignore_attr = TRUE)
})

test_that("the matrix is a first-class BPCells matrix", {
  m <- random_anndata_matrix(30, 15)
  store <- new_store("firstclass")
  write_anndata_zarr(store, m, "csr", chunks = 11)
  mat <- open_matrix_anndata_zarr(store)
  e <- expected(m)

  expect_equal(BPCells::colSums(mat), Matrix::colSums(e))
  expect_equal(BPCells::rowSums(mat), Matrix::rowSums(e))
  expect_equal(as_dgc(mat * 3), e * 3, ignore_attr = TRUE)
  expect_equal(as_dgc(t(mat)), Matrix::t(e), ignore_attr = TRUE)
  expect_equal(as_dgc(mat[3:10, c(2, 9, 30)]), e[3:10, c(2, 9, 30)], ignore_attr = TRUE)
  # binarize() keeps values above the threshold; the fixture has negative values too
  expect_equal(as.matrix(as_dgc(BPCells::binarize(mat))), 1 * as.matrix(e > 0), ignore_attr = TRUE)
  for (i in 1:3) expect_equal(BPCells::colSums(mat), Matrix::colSums(e))   # iterated repeatedly
  expect_output(show(mat), "AnnData zarr matrix in store")

  # convert to BPCells' own format
  dir <- tempfile("bpcells_dir_")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  written <- suppressMessages(BPCells::write_matrix_dir(mat, dir))
  expect_equal(as_dgc(written), e, ignore_attr = TRUE)
  expect_identical(dimnames(written), dimnames(mat))
})

test_that("any group can be opened, including a layer and a nested AnnData root", {
  m <- random_anndata_matrix()
  store <- new_store("layers")
  write_anndata_zarr(store, m, "csc", group = "layers/counts")
  mat <- open_matrix_anndata_zarr(store, group = "layers/counts")
  expect_equal(as_dgc(mat), expected(m), ignore_attr = TRUE)
  expect_equal(as_dgc(open_matrix_anndata_zarr(store, group = "/layers/counts/")), expected(m),
               ignore_attr = TRUE)

  # an AnnData object inside a larger store
  outer <- new_store("outer")
  write_group(outer)
  write_group(file.path(outer, "tables"))
  inner <- file.path(outer, "tables", "table")
  write_anndata_zarr(inner, m, "csr")
  expect_equal(as_dgc(open_matrix_anndata_zarr(inner)), expected(m), ignore_attr = TRUE)
})

test_that("an empty matrix and one with empty columns work", {
  m <- Matrix::sparseMatrix(i = c(1, 3), j = c(2, 5), x = c(1.5, 2.5), dims = c(4, 6))
  rownames(m) <- paste0("o", 1:4)
  colnames(m) <- paste0("v", 1:6)
  for (format in c("csc", "csr")) {
    store <- new_store(paste("sparse_edge", format))
    write_anndata_zarr(store, m, format)
    expect_equal(as_dgc(open_matrix_anndata_zarr(store)), expected(m), ignore_attr = TRUE)
  }

  # no stored entries at all: the data and indices arrays have length zero
  none <- Matrix::sparseMatrix(i = integer(), j = integer(), x = numeric(), dims = c(4, 6),
                               dimnames = dimnames(m))
  for (format in c("csc", "csr")) {
    store <- new_store(paste("no_entries", format))
    write_anndata_zarr(store, none, format)
    mat <- open_matrix_anndata_zarr(store)
    expect_equal(dim(mat), c(6, 4))
    expect_equal(as_dgc(mat), expected(none), ignore_attr = TRUE)
    expect_equal(BPCells::colSums(mat), rep(0, 4), ignore_attr = TRUE)
  }
})

test_that("bad stores and arguments give clear errors", {
  m <- random_anndata_matrix()
  store <- new_store("errors")
  write_anndata_zarr(store, m, "csc")

  expect_error(open_matrix_anndata_zarr(file.path(tempdir(), "no_such.zarr")), "not a directory")
  expect_error(open_matrix_anndata_zarr(store, "nothing"), "does not exist in the store")
  expect_error(open_matrix_anndata_zarr(c("a", "b")), "single string")
  expect_error(open_matrix_anndata_zarr(store, buffer_size = 0), "positive")

  # a dense X (a 2D array) is not supported yet
  dense <- new_store("dense")
  write_group(dense)
  dir.create(file.path(dense, "X"))
  writeLines('{"zarr_format": 2, "shape": [2, 2], "chunks": [2, 2], "dtype": "<f4", "compressor": null, "fill_value": 0, "order": "C", "filters": null}',
             file.path(dense, "X", ".zarray"))
  writeBin(writeBin(c(1, 2, 3, 4), raw(), size = 4), file.path(dense, "X", "0.0"))
  expect_error(open_matrix_anndata_zarr(dense), "dense array")

  # not a sparse AnnData group, and an unknown encoding
  plain <- new_store("plain")
  write_group(plain)
  write_group(file.path(plain, "X"))
  expect_error(open_matrix_anndata_zarr(plain), "encoding-type")
  weird <- new_store("weird")
  write_anndata_zarr(weird, m, "csc", encoding = "rec_array")
  expect_error(open_matrix_anndata_zarr(weird), "Unsupported matrix encoding: rec_array")

  # a shape that does not match the index pointers
  bad_shape <- new_store("bad_shape")
  write_anndata_zarr(bad_shape, m, "csc", shape = c(nrow(m), ncol(m) + 3))
  expect_error(open_matrix_anndata_zarr(bad_shape), "indptr")

  # a missing array
  missing <- new_store("missing_array")
  write_anndata_zarr(missing, m, "csc")
  unlink(file.path(missing, "X", "indices"), recursive = TRUE)
  expect_error(open_matrix_anndata_zarr(missing), "no array 'indices'")

  # values that are not numbers
  strings <- new_store("string_values")
  write_anndata_zarr(strings, m, "csc")
  unlink(file.path(strings, "X", "data"), recursive = TRUE)
  write_strings_v2(file.path(strings, "X", "data"), rep("a", length(m@x)))
  expect_error(open_matrix_anndata_zarr(strings), "Unsupported data type|does not hold numbers")
})
