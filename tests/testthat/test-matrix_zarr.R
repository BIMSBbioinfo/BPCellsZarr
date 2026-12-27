# write_matrix_zarr() and open_matrix_zarr(): BPCells matrices in a zarr store,
# in BPCells' own layout for an unpacked matrix. Unlike the AnnData matrices of
# open_matrix_anndata_zarr(), the matrix keeps its orientation: what is written
# is what comes back.

library(BPCells)

has_codec <- function(name) isTRUE(Rcppz5::z5_codecs()[[name]])
reference <- function(counts = FALSE, ...) random_anndata_matrix(counts = counts, ...)
iterable <- function(m, type = "double") {
  mat <- as(m, "IterableMatrix")
  if (type != "double") mat <- BPCells::convert_matrix_type(mat, type)
  mat
}
same_matrix <- function(mat, m) {
  expect_equal(dim(mat), dim(m))
  expect_identical(dimnames(mat), dimnames(m))
  expect_equal(as(mat, "dgCMatrix"), as(m, "dgCMatrix"), ignore_attr = TRUE)
}

test_that("a matrix reads back as written, for each type and zarr version", {
  m <- reference()
  counts <- reference(counts = TRUE)
  for (version in 2:3) {
    for (type in c("double", "float", "uint32_t")) {
      src <- if (type == "uint32_t") counts else m
      store <- new_store(paste("types", version, type))
      mat <- write_matrix_zarr(iterable(src, type), store, "mat", zarr_format = version)
      expect_s4_class(mat, "IterableMatrix")
      expect_identical(matrix_type(mat), type)
      expect_false(mat@transpose)
      same_matrix(mat, src)
      # and after opening it again
      same_matrix(open_matrix_zarr(store, "mat"), src)
    }
  }
})

test_that("the arrays are BPCells' unpacked layout, with the stored values", {
  m <- reference()
  for (version in 2:3) {
    store <- new_store(paste("layout", version))
    write_matrix_zarr(m, store, "mat", zarr_format = version, chunk_size = 50L)
    read <- function(key) Rcppz5::z5_read(store, paste0("mat/", key))

    expect_identical(Rcppz5::z5_attributes(store, "mat")$version, "unpacked-double-matrix-v2")
    expect_equal(read("index"), m@i)
    expect_equal(read("val"), m@x)
    expect_equal(read("idxptr"), m@p)
    expect_equal(read("shape"), dim(m))
    expect_identical(read("storage_order"), "col")
    expect_identical(read("row_names"), rownames(m))
    expect_identical(read("col_names"), colnames(m))

    info <- function(key) Rcppz5::z5_info(store, paste0("mat/", key))
    expect_identical(info("index")$dtype, "uint32")
    expect_identical(info("idxptr")$dtype, "uint64")
    expect_identical(info("val")$dtype, "float64")
    expect_equal(info("val")$chunks, 50)
    expect_equal(info("val")$shape, length(m@x))
  }
  # the type of the values is that of the matrix
  store <- new_store("layout_types")
  write_matrix_zarr(iterable(m, "float"), store, "f")
  write_matrix_zarr(iterable(reference(counts = TRUE), "uint32_t"), store, "u")
  expect_identical(Rcppz5::z5_info(store, "f/val")$dtype, "float32")
  expect_identical(Rcppz5::z5_info(store, "u/val")$dtype, "uint32")
  expect_identical(Rcppz5::z5_attributes(store, "f")$version, "unpacked-float-matrix-v2")
  expect_identical(Rcppz5::z5_attributes(store, "u")$version, "unpacked-uint-matrix-v2")
})

test_that("it agrees with BPCells' own unpacked writer", {
  m <- reference(n_obs = 40, n_var = 25)
  store <- new_store("vs_dir")
  mat <- write_matrix_zarr(m, store, "mat")
  dir <- tempfile("bpcells_dir")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  reference_mat <- BPCells::write_matrix_dir(as(m, "IterableMatrix"), dir, compress = FALSE)
  expect_equal(as(mat, "dgCMatrix"), as(reference_mat, "dgCMatrix"), ignore_attr = TRUE)
  expect_identical(dimnames(mat), dimnames(reference_mat))
  expect_identical(BPCells::storage_order(mat), BPCells::storage_order(reference_mat))
})

test_that("a transposed matrix is written row-major, and comes back transposed", {
  m <- reference()
  store <- new_store("transposed")
  mat <- write_matrix_zarr(t(as(m, "IterableMatrix")), store, "mat")
  expect_true(mat@transpose)
  expect_identical(BPCells::storage_order(mat), "row")
  expect_equal(dim(mat), rev(dim(m)))
  expect_identical(dimnames(mat), rev(dimnames(m)))
  expect_equal(as(mat, "dgCMatrix"), as(Matrix::t(m), "dgCMatrix"), ignore_attr = TRUE)
  # what is stored is the arrays of m, as a row-major matrix of the shape of t(m)
  expect_identical(Rcppz5::z5_read(store, "mat/storage_order"), "row")
  expect_equal(Rcppz5::z5_read(store, "mat/shape"), rev(dim(m)))
  expect_equal(Rcppz5::z5_read(store, "mat/index"), m@i)
  expect_equal(Rcppz5::z5_read(store, "mat/idxptr"), m@p)
  expect_identical(Rcppz5::z5_read(store, "mat/row_names"), colnames(m))
  expect_identical(Rcppz5::z5_read(store, "mat/col_names"), rownames(m))
  # and it can be transposed back
  expect_equal(as(t(mat), "dgCMatrix"), as(m, "dgCMatrix"), ignore_attr = TRUE)
})

test_that("a dgCMatrix, transforms and matrices from other stores can be written", {
  m <- reference(n_obs = 60, n_var = 20)
  mat <- as(m, "IterableMatrix")

  store <- new_store("sources")
  same_matrix(write_matrix_zarr(m, store, "dgc"), m)
  same_matrix(write_matrix_zarr(mat * 2, store, "scaled"), m * 2)

  # entries of a column come out of a subset in another order, and are sorted
  perm <- c(40:60, 1:39)
  same_matrix(write_matrix_zarr(mat[perm, ], store, "rows"), m[perm, ])
  cols <- c(9, 2, 15, 4)
  same_matrix(write_matrix_zarr(mat[, cols], store, "cols"), m[, cols])
  sorted <- Rcppz5::z5_read(store, "rows/index")
  ptr <- Rcppz5::z5_read(store, "rows/idxptr")
  for (j in seq_len(length(ptr) - 1)) {
    column <- sorted[seq_len(ptr[j + 1] - ptr[j]) + ptr[j]]
    expect_false(is.unsorted(column))
  }

  # from a zarr matrix to another, and from an AnnData store to a BPCells layout
  from_zarr <- write_matrix_zarr(open_matrix_zarr(store, "dgc"), store, "copy")
  same_matrix(from_zarr, m)
  anndata <- new_store("anndata_source")
  write_anndata_zarr(anndata, m, "csr")
  converted <- write_matrix_zarr(open_matrix_anndata_zarr(anndata), new_store("anndata_target"), "mat")
  expect_equal(as(converted, "dgCMatrix"), as(Matrix::t(m), "dgCMatrix"), ignore_attr = TRUE)
})

test_that("chunk and buffer sizes do not change the matrix, chunk size sets the chunks", {
  m <- reference(n_obs = 80, n_var = 40, density = 0.2)
  nnz <- length(m@x)
  expect_gt(nnz, 300)
  for (sizes in list(c(7, 1), c(7, 5), c(64, 1000), c(1000, 3), c(100000, 100000))) {
    store <- new_store(paste("sizes", sizes[1], sizes[2]))
    mat <- write_matrix_zarr(m, store, "mat", chunk_size = sizes[1], buffer_size = sizes[2])
    same_matrix(mat, m)
    expect_equal(Rcppz5::z5_info(store, "mat/val")$chunks, sizes[1])
    expect_length(list.files(file.path(store, "mat", "val")), ceiling(nnz / sizes[1]))
  }
  # reading in pieces smaller and larger than the chunks
  store <- new_store("read_sizes")
  write_matrix_zarr(m, store, "mat", chunk_size = 50L)
  for (buffer in c(1L, 7L, 64L, 16384L)) {
    same_matrix(open_matrix_zarr(store, "mat", buffer_size = buffer), m)
  }
  expect_error(write_matrix_zarr(m, new_store("bad_chunk"), "mat", chunk_size = 0), "chunk_size")
})

test_that("codecs and levels", {
  m <- reference()
  codecs <- c("raw", "zlib", "gzip", "bzip2", "zstd", "blosc")
  for (version in 2:3) {
    for (codec in codecs) {
      if (codec != "raw" && !has_codec(codec)) next
      store <- new_store(paste("codec", version, codec))
      mat <- write_matrix_zarr(m, store, "mat", codec = codec, zarr_format = version)
      same_matrix(mat, m)
    }
  }
  store <- new_store("codec_level")
  same_matrix(write_matrix_zarr(m, store, "low", level = 1L), m)
  same_matrix(write_matrix_zarr(m, store, "high", level = 9L), m)
  # a codec that is not available, or not valid for the version, is an error
  # and leaves nothing behind
  store <- new_store("codec_bad")
  expect_error(write_matrix_zarr(m, store, "mat", codec = "nonsense"))
  expect_error(write_matrix_zarr(m, store, "mat", codec = "lz4", zarr_format = 2L), "lz4")
  expect_false(dir.exists(store))   # the store was created for it, so it is removed again
  expect_error(write_matrix_zarr(m, store, "mat", codec = 1), "codec")
})

test_that("empty matrices, empty columns and matrices without names", {
  none <- Matrix::sparseMatrix(i = integer(), j = integer(), x = numeric(), dims = c(4, 6))
  store <- new_store("empty")
  mat <- write_matrix_zarr(none, store, "none")
  expect_equal(dim(mat), c(4, 6))
  expect_equal(as(mat, "dgCMatrix"), none, ignore_attr = TRUE)
  expect_equal(Rcppz5::z5_read(store, "none/idxptr"), rep(0, 7))
  expect_null(dimnames(mat)[[1]])

  sparse <- Matrix::sparseMatrix(i = c(1, 3), j = c(2, 5), x = c(1.5, 2.5), dims = c(4, 6))
  same_matrix(write_matrix_zarr(sparse, store, "gaps"), sparse)
  # empty columns at the end, and a transposed matrix with them
  trailing <- Matrix::sparseMatrix(i = c(1, 2), j = c(1, 2), x = c(1, 2), dims = c(3, 5))
  same_matrix(write_matrix_zarr(trailing, store, "trailing"), trailing)
  tt <- write_matrix_zarr(t(as(trailing, "IterableMatrix")), store, "trailing_t")
  expect_equal(as(tt, "dgCMatrix"), as(Matrix::t(trailing), "dgCMatrix"), ignore_attr = TRUE)

  # only rows or only columns named
  half <- reference()
  rownames(half) <- NULL
  mat <- write_matrix_zarr(half, store, "half")
  expect_null(rownames(mat))
  expect_identical(colnames(mat), colnames(half))
  same_matrix(mat, half)

  zero_cols <- Matrix::sparseMatrix(i = integer(), j = integer(), x = numeric(), dims = c(4, 0))
  expect_equal(dim(write_matrix_zarr(zero_cols, store, "zero_cols")), c(4, 0))
})

test_that("it is a first-class BPCells matrix", {
  m <- reference(n_obs = 50, n_var = 18)
  store <- new_store("first_class")
  mat <- write_matrix_zarr(m, store, "mat")
  expect_equal(BPCells::colSums(mat), Matrix::colSums(m))
  expect_equal(BPCells::rowSums(mat), Matrix::rowSums(m))
  expect_equal(as(mat * 3, "dgCMatrix"), as(m * 3, "dgCMatrix"), ignore_attr = TRUE)
  expect_equal(as(mat[3:20, c(1, 5, 9)], "dgCMatrix"), as(m[3:20, c(1, 5, 9)], "dgCMatrix"), ignore_attr = TRUE)
  expect_equal(as(t(mat), "dgCMatrix"), as(Matrix::t(m), "dgCMatrix"), ignore_attr = TRUE)
  B <- matrix(rnorm(ncol(m) * 3), ncol(m), 3)
  expect_equal(mat %*% B, as.matrix(m %*% B), ignore_attr = TRUE)
  expect_output(show(mat), "Zarr matrix in store")

  dir <- tempfile("as_dir")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  expect_equal(as(BPCells::write_matrix_dir(mat, dir), "dgCMatrix"), as(m, "dgCMatrix"), ignore_attr = TRUE)
  # a matrix can be iterated again and again
  for (i in 1:5) expect_equal(BPCells::colSums(mat), Matrix::colSums(m))
})

test_that("the path and group are slots, and a store can be moved", {
  m <- reference()
  store <- new_store("movable")
  mat <- write_matrix_zarr(m, store, "assays/counts")
  expect_identical(mat@group, "assays/counts")
  expect_identical(mat@path, normalizePath(store))

  moved <- new_store("moved")
  expect_true(file.rename(store, moved))
  expect_error(as(mat, "dgCMatrix"))
  mat@path <- normalizePath(moved)
  same_matrix(mat, m)
})

test_that("a matrix saved with saveRDS() reads in a new R session", {
  skip_on_cran()
  skip_if_not_installed("callr")
  m <- reference()
  store <- new_store("rds")
  rds <- file.path(store, "mat.rds")
  saveRDS(write_matrix_zarr(m, store, "mat"), rds)
  # loading the matrix loads BPCellsZarr, which has to load Rcppz5 for its C
  # interface: nothing else calls Rcppz5 before the matrix is read
  got <- callr::r(
    function(rds) methods::as(readRDS(rds), "dgCMatrix"),
    args = list(rds = rds), libpath = .libPaths()
  )
  expect_equal(got, as(m, "dgCMatrix"), ignore_attr = TRUE)
})

test_that("several matrices share a store, in nested groups", {
  a <- reference(seed = 1)
  b <- reference(seed = 2, n_obs = 10, n_var = 30)
  store <- new_store("shared")
  ma <- write_matrix_zarr(a, store, "assays/a/counts")
  mb <- write_matrix_zarr(b, store, "assays/b/counts")
  mc <- write_matrix_zarr(a, store, "/top/")
  same_matrix(ma, a)
  same_matrix(mb, b)
  same_matrix(mc, a)
  expect_identical(mc@group, "top")
  # the groups on the way are groups
  expect_identical(sort(list.files(file.path(store, "assays"))), c("a", "b"))
  expect_true(file.exists(file.path(store, "assays", ".zgroup")))
  # rewriting one leaves the others alone
  write_matrix_zarr(a * 2, store, "assays/a/counts", overwrite = TRUE)
  same_matrix(open_matrix_zarr(store, "assays/b/counts"), b)
})

test_that("overwriting replaces the matrix, also one that is read from the group", {
  m <- reference()
  store <- new_store("overwrite")
  mat <- write_matrix_zarr(m, store, "mat")

  expect_error(write_matrix_zarr(m * 2, store, "mat"), "already exists")
  same_matrix(open_matrix_zarr(store, "mat"), m)

  # the new matrix is computed from the one it replaces
  doubled <- write_matrix_zarr(mat * 2, store, "mat", overwrite = TRUE)
  same_matrix(doubled, m * 2)
  same_matrix(open_matrix_zarr(store, "mat"), m * 2)
  # with other chunking, the old chunk files are gone
  rechunked <- write_matrix_zarr(doubled, store, "mat", overwrite = TRUE, chunk_size = 11L)
  same_matrix(rechunked, m * 2)
  expect_length(list.files(file.path(store, "mat", "val")), ceiling(length(m@x) / 11))

  # nothing is left next to it
  expect_identical(list.files(store, all.files = TRUE, no.. = TRUE), c(".zgroup", "mat"))
  expect_identical(list.files(file.path(store, "mat"), all.files = TRUE, no.. = TRUE),
                   c(".zattrs", ".zgroup", "col_names", "idxptr", "index", "row_names", "shape",
                     "storage_order", "val"))
})

test_that("a group that does not hold a matrix is not replaced", {
  store <- new_store("not_a_matrix")
  m <- reference()
  write_anndata_zarr(store, m, "csr")
  expect_error(write_matrix_zarr(m, store, "X", overwrite = TRUE), "does not hold a matrix written by BPCells")
  expect_error(write_matrix_zarr(m, store, "obs", overwrite = TRUE), "does not hold a matrix written by BPCells")
  # and the store is as it was
  expect_equal(as(open_matrix_anndata_zarr(store), "dgCMatrix"), as(Matrix::t(m), "dgCMatrix"), ignore_attr = TRUE)
  expect_false(any(grepl("writing", list.files(store))))
  # a matrix can be written next to them
  mat <- write_matrix_zarr(m, store, "native", zarr_format = 2L)
  same_matrix(mat, m)
})

test_that("a failed write leaves nothing behind and keeps the old matrix", {
  m <- reference(n_obs = 60, n_var = 30)
  store <- new_store("failure")
  write_matrix_zarr(m, store, "keep", chunk_size = 20L)
  source <- write_matrix_zarr(m, store, "source", chunk_size = 20L)

  # a source that cannot be opened
  broken <- source
  broken@group <- "missing"
  expect_error(write_matrix_zarr(broken, store, "keep", overwrite = TRUE))
  expect_error(write_matrix_zarr(broken, store, "new"))
  # a source whose data cannot be decoded halfway
  garbage <- as.raw(c(1:3, 255, 254, 253, 1:30))
  writeBin(garbage, file.path(store, "source", "val", "1"))
  expect_error(write_matrix_zarr(source, store, "keep", overwrite = TRUE))
  expect_error(write_matrix_zarr(source, store, "new"))

  expect_identical(sort(list.files(store)), c("keep", "source"))
  same_matrix(open_matrix_zarr(store, "keep"), m)
  expect_false(any(grepl("[.]writing|[.]old", list.files(store, recursive = TRUE, all.files = TRUE))))
})

test_that("zarr formats do not mix in a store", {
  m <- reference()
  store <- new_store("mixed")
  write_matrix_zarr(m, store, "v2", zarr_format = 2L)
  expect_error(write_matrix_zarr(m, store, "v3", zarr_format = 3L))
  expect_identical(list.files(store), "v2")
  same_matrix(open_matrix_zarr(store, "v2"), m)
})

test_that("a stored matrix that is not a readable BPCells matrix gives clear errors", {
  m <- reference()
  store <- new_store("bad_open")
  write_matrix_zarr(m, store, "mat")

  expect_error(open_matrix_zarr(store, "nothing"), "does not exist")
  expect_error(open_matrix_zarr(file.path(store, "nowhere"), "mat"), "not a directory")

  Rcppz5::z5_create_group(store, "plain")
  expect_error(open_matrix_zarr(store, "plain"), "no `version` attribute")

  # packed matrices are BPCells' bit-packed layout, which this package does not read
  Rcppz5::z5_set_attributes(store, "mat", list(version = "packed-uint-matrix-v2"))
  expect_error(open_matrix_zarr(store, "mat"), "bit-packed")
  Rcppz5::z5_set_attributes(store, "mat", list(version = "something-else"))
  expect_error(open_matrix_zarr(store, "mat"), "unknown matrix version")
  Rcppz5::z5_set_attributes(store, "mat", list(version = "unpacked-double-matrix-v2"))
  same_matrix(open_matrix_zarr(store, "mat"), m)

  # the version-1 layout stores idxptr as 32-bit integers; it reads the same
  Rcppz5::z5_set_attributes(store, "mat", list(version = "unpacked-double-matrix-v1"))
  same_matrix(open_matrix_zarr(store, "mat"), m)
  Rcppz5::z5_set_attributes(store, "mat", list(version = "unpacked-double-matrix-v2"))

  Rcppz5::z5_write("sideways", store, "mat/storage_order", overwrite = TRUE)
  expect_error(open_matrix_zarr(store, "mat"), "storage_order")
  Rcppz5::z5_write("col", store, "mat/storage_order", overwrite = TRUE)
  same_matrix(open_matrix_zarr(store, "mat"), m)

  Rcppz5::z5_write(c(dim(m)[1], dim(m)[2] + 1), store, "mat/shape", dtype = "uint32", overwrite = TRUE)
  expect_error(open_matrix_zarr(store, "mat"), "idxptr")
  Rcppz5::z5_write(dim(m), store, "mat/shape", dtype = "uint32", overwrite = TRUE)

  Rcppz5::z5_write(paste0("x", 1:3), store, "mat/row_names", overwrite = TRUE)
  expect_error(open_matrix_zarr(store, "mat"), "names for")
  Rcppz5::z5_write(rownames(m), store, "mat/row_names", overwrite = TRUE)

  unlink(file.path(store, "mat", "idxptr"), recursive = TRUE)
  expect_error(open_matrix_zarr(store, "mat"), "no array 'idxptr'")
})

test_that("arguments are checked", {
  m <- reference()
  store <- new_store("args")
  expect_error(write_matrix_zarr("not a matrix", store, "mat"), "IterableMatrix")
  expect_error(write_matrix_zarr(m, 1, "mat"), "`path`")
  expect_error(write_matrix_zarr(m, store, c("a", "b")), "`group`")
  expect_error(write_matrix_zarr(m, store, ""), "must not be empty")
  expect_error(write_matrix_zarr(m, store, "/"), "must not be empty")
  expect_error(write_matrix_zarr(m, store, "mat", zarr_format = 4L), "`zarr_format`")
  expect_error(write_matrix_zarr(m, store, "mat", overwrite = NA), "`overwrite`")
  expect_error(write_matrix_zarr(m, store, "mat", buffer_size = -1), "`buffer_size`")
  expect_error(write_matrix_zarr(m, store, "mat", level = 0), "`level`")
  expect_error(write_matrix_zarr(m, store, "../mat"))
  expect_false(dir.exists(file.path(store, "mat")))
  expect_error(open_matrix_zarr(store, NA_character_), "`group`")
  expect_error(open_matrix_zarr(store, "mat", buffer_size = 0), "`buffer_size`")
})

test_that("a failed write removes what it created, and only that", {
  m <- reference()
  # a new store, and a group on the way in a new store
  store <- new_store("clean_new")
  expect_error(write_matrix_zarr(m, store, "a/b/mat", codec = "nonsense"))
  expect_false(dir.exists(store))

  # an existing store with a group on the way: only the groups that are new go
  existing <- new_store("clean_existing")
  write_matrix_zarr(m, existing, "kept/mat")
  expect_error(write_matrix_zarr(m, existing, "kept/new/deeper/mat", codec = "nonsense"))
  expect_error(write_matrix_zarr(m, existing, "other/mat", codec = "nonsense"))
  expect_identical(sort(list.files(existing)), "kept")
  expect_identical(list.files(file.path(existing, "kept")), "mat")
  same_matrix(open_matrix_zarr(existing, "kept/mat"), m)
})

test_that("an interrupted write stops, leaves nothing behind and keeps the old matrix", {
  skip_on_cran()
  skip_on_os("windows")
  set.seed(3)
  m <- Matrix::rsparsematrix(4000, 1500, 0.1)
  m@x <- as.numeric(rpois(length(m@x), 2) + 1)
  mat <- BPCells::convert_matrix_type(as(m, "IterableMatrix"), "uint32_t")
  # a delayed matrix of 40 times as many entries, never held in memory: the
  # write takes seconds, so the interrupt arrives while it runs
  big <- do.call(cbind, rep(list(mat), 40))

  store <- new_store("interrupted")
  keep <- write_matrix_zarr(mat[1:100, 1:30], store, "keep")
  interrupt_soon <- function() {
    system2("sh", c("-c", shQuote(sprintf("sleep 0.5; kill -INT %d", Sys.getpid()))), wait = FALSE)
  }

  for (target in c("new", "keep")) {
    interrupt_soon()
    started <- Sys.time()
    outcome <- tryCatch({
      write_matrix_zarr(big, store, target, overwrite = TRUE)
      "finished"
    }, interrupt = function(i) "interrupted")
    expect_identical(outcome, "interrupted")
    expect_lt(as.numeric(Sys.time() - started, units = "secs"), 8)
    expect_identical(sort(list.files(store)), "keep")
    same_matrix(open_matrix_zarr(store, "keep"), keep)
  }

  # a store and groups that the write created are removed again
  fresh <- new_store("interrupted_fresh")
  interrupt_soon()
  outcome <- tryCatch({
    write_matrix_zarr(big, fresh, "a/b/c")
    "finished"
  }, interrupt = function(i) "interrupted")
  expect_identical(outcome, "interrupted")
  expect_false(dir.exists(fresh))
})
