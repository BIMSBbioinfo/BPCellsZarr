# write_matrix_anndata_zarr(): BPCells matrices as the sparse matrix of an AnnData
# store. The matrix is transposed on the way, as in BPCells' HDF5 writer: BPCells
# has the features as rows, AnnData's X has the observations as rows. In these
# tests `m` is AnnData's X (observations in rows, as random_anndata_matrix()
# makes it) and `bp(m)` is the same data the way BPCells has it.

library(BPCells)

has_codec <- function(name) isTRUE(Rcppz5::z5_codecs()[[name]])
reference <- function(counts = FALSE, ...) random_anndata_matrix(counts = counts, ...)
bp <- function(m, type = "double") {
  mat <- as(Matrix::t(m), "IterableMatrix")
  if (type != "double") mat <- BPCells::convert_matrix_type(mat, type)
  mat
}
# what opening the store gives: features as rows, observations as columns
same_matrix <- function(mat, expected) {
  expect_equal(dim(mat), dim(expected))
  expect_identical(dimnames(mat), dimnames(expected))
  expect_equal(as(mat, "dgCMatrix"), as(expected, "dgCMatrix"), ignore_attr = TRUE)
}
# the same entries, whatever the names (the default names 0, 1, ... are not NULL)
same_values <- function(mat, expected) {
  a <- as(mat, "dgCMatrix")
  b <- as(expected, "dgCMatrix")
  dimnames(a) <- NULL
  dimnames(b) <- NULL
  expect_equal(a, b)
}
read <- function(store, key) Rcppz5::z5_read(store, key)
attrs <- function(store, key) Rcppz5::z5_attributes(store, key)
text <- function(...) paste(readLines(file.path(...), warn = FALSE), collapse = "\n")
# what AnnData and SpatialData add to a store: a copy of the metadata of
# everything in it, which does not list what is written afterwards
add_consolidated <- function(dir, version) {
  if (version == 3) {
    file <- file.path(dir, "zarr.json")
    json <- paste(readLines(file), collapse = "\n")
    closing <- max(gregexpr("}", json, fixed = TRUE)[[1]])   # the end of the root object
    writeLines(paste0(
      substr(json, 1, closing - 1),
      ', "consolidated_metadata": {"kind": "inline", "must_understand": false, "metadata": {}}}'
    ), file)
  } else {
    writeLines('{"zarr_consolidated_format": 1, "metadata": {}}', file.path(dir, ".zmetadata"))
  }
}

test_that("a matrix reads back as written, for each type and zarr version", {
  m <- reference()
  counts <- reference(counts = TRUE)
  for (version in 2:3) {
    for (type in c("double", "float", "uint32_t")) {
      src <- if (type == "uint32_t") counts else m
      store <- new_store(paste("ad types", version, type))
      mat <- write_matrix_anndata_zarr(bp(src, type), store, zarr_format = version)
      expect_s4_class(mat, "IterableMatrix")
      expect_identical(matrix_type(mat), type)
      same_matrix(mat, Matrix::t(src))
      same_matrix(open_matrix_anndata_zarr(store), Matrix::t(src))
    }
  }
})

test_that("the store is an AnnData object: X, obs and var, as the file format says", {
  m <- reference()
  csr <- as(m, "RsparseMatrix")
  for (version in 2:3) {
    store <- new_store(paste("ad layout", version))
    write_matrix_anndata_zarr(bp(m), store, zarr_format = version, chunk_size = 50L)

    expect_identical(attrs(store, "")[["encoding-type"]], "anndata")
    expect_identical(attrs(store, "")[["encoding-version"]], "0.1.0")

    x <- attrs(store, "X")
    expect_identical(x[["encoding-type"]], "csr_matrix")
    expect_identical(x[["encoding-version"]], "0.1.0")
    expect_equal(as.numeric(x$shape), dim(m))   # observations x features
    expect_equal(read(store, "X/data"), csr@x)
    expect_equal(read(store, "X/indices"), csr@j)
    expect_equal(read(store, "X/indptr"), csr@p)
    info <- function(key) Rcppz5::z5_info(store, key)
    expect_identical(info("X/data")$dtype, "float64")
    expect_identical(info("X/indices")$dtype, "int32")
    expect_identical(info("X/indptr")$dtype, "int64")
    expect_equal(info("X/data")$chunks, 50)

    for (axis in c("obs", "var")) {
      group <- attrs(store, axis)
      expect_identical(group[["encoding-type"]], "dataframe")
      expect_identical(group[["encoding-version"]], "0.2.0")
      expect_identical(group[["_index"]], "_index")
      expect_length(group[["column-order"]], 0)
      expect_identical(attrs(store, paste0(axis, "/_index"))[["encoding-type"]], "string-array")
      expect_identical(attrs(store, paste0(axis, "/_index"))[["encoding-version"]], "0.2.0")
      expect_identical(info(paste0(axis, "/_index"))$dtype, "string")
    }
    expect_identical(read(store, "obs/_index"), rownames(m))
    expect_identical(read(store, "var/_index"), colnames(m))
    expect_setequal(setdiff(list.files(store), "zarr.json"), c("X", "obs", "var"))
  }
})

test_that("a matrix that is row-major in BPCells is a csc_matrix", {
  m <- reference()
  # the row-major matrix with the features as rows: m's own arrays, transposed
  mat <- t(as(m, "IterableMatrix"))
  expect_true(mat@transpose)
  for (version in 2:3) {
    store <- new_store(paste("ad csc", version))
    res <- write_matrix_anndata_zarr(mat, store, zarr_format = version)
    expect_identical(attrs(store, "X")[["encoding-type"]], "csc_matrix")
    expect_equal(as.numeric(attrs(store, "X")$shape), dim(m))
    expect_equal(read(store, "X/data"), m@x)
    expect_equal(read(store, "X/indices"), m@i)
    expect_equal(read(store, "X/indptr"), m@p)
    expect_identical(read(store, "obs/_index"), rownames(m))
    same_matrix(res, Matrix::t(m))
  }
})

test_that("matrices without names get 0, 1, 2, ... as the AnnData default", {
  m <- reference()
  dimnames(m) <- NULL
  store <- new_store("ad no names")
  mat <- write_matrix_anndata_zarr(bp(m), store)
  expect_identical(read(store, "obs/_index"), as.character(0:(nrow(m) - 1)))
  expect_identical(read(store, "var/_index"), as.character(0:(ncol(m) - 1)))
  same_values(mat, Matrix::t(m))

  # only one dimension named
  half <- reference()
  rownames(half) <- NULL
  store <- new_store("ad half names")
  write_matrix_anndata_zarr(bp(half), store)
  expect_identical(read(store, "obs/_index"), as.character(0:(nrow(half) - 1)))
  expect_identical(read(store, "var/_index"), colnames(half))

  # numbers are written in decimal notation: as.character(100000) is "1e+05"
  wide <- Matrix::sparseMatrix(i = 2, j = 100001, x = 1, dims = c(3, 100001))
  store <- new_store("ad wide")
  write_matrix_anndata_zarr(wide, store, chunk_size = 1e5)
  expect_identical(read(store, "var/_index"), as.character(0:2))
  index <- read(store, "obs/_index")
  expect_identical(index[c(1, 100000, 100001)], c("0", "99999", "100000"))
})

test_that("a dgCMatrix, transforms and matrices from other stores can be written", {
  m <- reference(n_obs = 60, n_var = 20)
  mat <- bp(m)

  store <- new_store("ad sources")
  same_matrix(write_matrix_anndata_zarr(Matrix::t(m), store, "dgc"), Matrix::t(m))
  same_matrix(write_matrix_anndata_zarr(mat * 2, store, "scaled"), Matrix::t(m) * 2)

  # entries of a column come out of a subset in another order, and are sorted
  perm <- c(15:20, 1:14)
  rows <- new_store("ad rows")
  same_matrix(write_matrix_anndata_zarr(mat[perm, ], rows), Matrix::t(m)[perm, ])
  indices <- read(rows, "X/indices")
  ptr <- read(rows, "X/indptr")
  for (j in seq_len(length(ptr) - 1)) {
    row <- indices[seq_len(ptr[j + 1] - ptr[j]) + ptr[j]]
    expect_false(is.unsorted(row))
  }
  cols <- c(9, 2, 15, 4)
  same_matrix(write_matrix_anndata_zarr(mat[, cols], new_store("ad cols")), Matrix::t(m)[, cols])

  # from one zarr store to another, from native BPCells layout, from an AnnData store
  copy <- write_matrix_anndata_zarr(open_matrix_anndata_zarr(store, "dgc"), store, "copy")
  same_matrix(copy, Matrix::t(m))
  native <- write_matrix_zarr(mat, store, "native")
  same_matrix(write_matrix_anndata_zarr(native, new_store("ad from native"), "X"), Matrix::t(m))
})

test_that("it agrees with BPCells' own AnnData writer for HDF5", {
  m <- reference()
  file <- tempfile(fileext = ".h5")
  on.exit(unlink(file), add = TRUE)
  h5 <- BPCells::write_matrix_anndata_hdf5(bp(m), file)
  store <- new_store("ad vs hdf5")
  mat <- write_matrix_anndata_zarr(bp(m), store)
  same_values(mat, h5)
  expect_identical(matrix_type(mat), matrix_type(h5))
  expect_identical(attrs(store, "X")[["encoding-type"]], "csr_matrix")
})

test_that("chunk and buffer sizes do not change the matrix, chunk size sets the chunks", {
  m <- reference(n_obs = 80, n_var = 30)
  for (sizes in list(c(1, 1), c(7, 5), c(100, 3), c(262144, 16384))) {
    store <- new_store(paste("ad sizes", sizes[1]))
    mat <- write_matrix_anndata_zarr(bp(m), store, chunk_size = sizes[1], buffer_size = sizes[2])
    same_matrix(mat, Matrix::t(m))
    if (sizes[1] <= length(m@x)) expect_equal(Rcppz5::z5_info(store, "X/data")$chunks, sizes[1])
    expect_equal(Rcppz5::z5_info(store, "obs/_index")$chunks, min(sizes[1], nrow(m)))
  }
})

test_that("codecs, for the matrix and for the index", {
  m <- reference(n_obs = 70, n_var = 25)
  for (version in 2:3) {
    for (codec in c("raw", "zlib", "gzip", "zstd", "blosc")) {
      if (codec != "raw" && !has_codec(codec)) next
      if (version == 3 && codec == "zlib") next   # zarr v3 knows gzip
      store <- new_store(paste("ad codec", version, codec))
      mat <- write_matrix_anndata_zarr(bp(m), store, codec = codec, chunk_size = 100L, zarr_format = version)
      same_matrix(mat, Matrix::t(m))
      expect_identical(read(store, "var/_index"), colnames(m))
    }
  }
  expect_error(write_matrix_anndata_zarr(bp(m), new_store("ad bad codec"), codec = "nonsense"))
})

test_that("empty matrices, empty columns and edge shapes", {
  none <- Matrix::sparseMatrix(i = integer(), j = integer(), x = numeric(), dims = c(4, 6))
  store <- new_store("ad empty")
  mat <- write_matrix_anndata_zarr(none, store)
  expect_equal(dim(mat), c(4, 6))
  same_values(mat, none)
  expect_equal(read(store, "X/indptr"), rep(0, 7))
  expect_identical(read(store, "obs/_index"), as.character(0:5))

  trailing <- Matrix::sparseMatrix(i = c(1, 2), j = c(1, 2), x = c(1, 2), dims = c(3, 5))
  store <- new_store("ad trailing")
  mat <- write_matrix_anndata_zarr(trailing, store)
  same_values(mat, trailing)
  expect_equal(read(store, "X/indptr"), c(0, 1, 2, 2, 2, 2))
  tt <- write_matrix_anndata_zarr(t(as(trailing, "IterableMatrix")), new_store("ad trailing t"))
  same_values(tt, Matrix::t(trailing))

  one <- Matrix::sparseMatrix(i = 1, j = 1, x = 5, dims = c(1, 1))
  same_values(write_matrix_anndata_zarr(one, new_store("ad one")), one)

  # no observations at all
  zero_cols <- Matrix::sparseMatrix(i = integer(), j = integer(), x = numeric(), dims = c(4, 0))
  zero <- write_matrix_anndata_zarr(zero_cols, new_store("ad zero obs"))
  expect_equal(dim(zero), c(4, 0))
})

test_that("it is a first-class BPCells matrix", {
  m <- reference(n_obs = 50, n_var = 18)
  store <- new_store("ad first class")
  mat <- write_matrix_anndata_zarr(bp(m), store)
  expect_equal(BPCells::colSums(mat), Matrix::rowSums(m))
  expect_equal(BPCells::rowSums(mat), Matrix::colSums(m))
  expect_equal(as(mat * 3, "dgCMatrix"), as(Matrix::t(m) * 3, "dgCMatrix"), ignore_attr = TRUE)
  expect_output(show(mat), "AnnData zarr matrix in store")
  dir <- tempfile("ad_as_dir")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  expect_equal(as(BPCells::write_matrix_dir(mat, dir), "dgCMatrix"), as(Matrix::t(m), "dgCMatrix"), ignore_attr = TRUE)
  for (i in 1:5) expect_equal(BPCells::colSums(mat), Matrix::rowSums(m))
})

test_that("a matrix is added to the store of an AnnData object, which is kept", {
  m <- reference()
  store <- new_store("ad existing")
  write_anndata_zarr(store, m, "csr")   # as another program writes it: X, obs, var
  files <- function() c(obs = text(store, "obs", ".zattrs"), var = text(store, "var", ".zattrs"),
                        x = text(store, "X", ".zattrs"))
  before <- files()
  index <- read(store, "obs/_index")

  layer <- write_matrix_anndata_zarr(bp(m) * 2, store, "layers/counts")
  same_matrix(layer, Matrix::t(m) * 2)
  same_matrix(open_matrix_anndata_zarr(store, "layers/counts"), Matrix::t(m) * 2)
  expect_equal(as(open_matrix_anndata_zarr(store), "dgCMatrix"), as(Matrix::t(m), "dgCMatrix"), ignore_attr = TRUE)
  # `layers` is a dict, the store an AnnData object, and what was there is as it was
  expect_identical(attrs(store, "layers")[["encoding-type"]], "dict")
  expect_identical(attrs(store, "")[["encoding-type"]], "anndata")
  expect_identical(files(), before)
  expect_identical(read(store, "obs/_index"), index)
  expect_setequal(list.files(store), c("X", "layers", "obs", "var"))

  # a second layer in `layers` leaves its attributes alone
  write_matrix_anndata_zarr(bp(m) * 3, store, "layers/other")
  expect_identical(attrs(store, "layers")[["encoding-type"]], "dict")
  expect_setequal(list.files(file.path(store, "layers")), c("counts", "other"))
})

test_that("obs and var that are there have to fit the matrix", {
  m <- reference()
  store <- new_store("ad mismatch")
  write_anndata_zarr(store, m, "csr")
  listing <- function() sort(list.files(store, recursive = TRUE, all.files = TRUE))
  before <- listing()

  expect_error(write_matrix_anndata_zarr(bp(m)[1:5, ], store, "layers/bad"),
               "'var' .* has 14 entries, but the matrix has 5 features")
  expect_error(write_matrix_anndata_zarr(bp(m)[, 1:5], store, "layers/bad"),
               "'obs' .* has 25 entries, but the matrix has 5 observations")
  expect_identical(listing(), before)
})

test_that("names that are not the index in the store give a warning, and the store keeps its index", {
  m <- reference()
  store <- new_store("ad other names")
  write_matrix_anndata_zarr(bp(m), store)
  perm <- c(14:1)
  expect_warning(
    mat <- write_matrix_anndata_zarr(bp(m)[perm, ], store, "layers/permuted"),
    "row names of the matrix are not the index of 'var'"
  )
  expect_identical(read(store, "var/_index"), colnames(m))
  expect_identical(rownames(mat), colnames(m))   # the names of the store

  renamed <- bp(m)
  dimnames(renamed) <- list(rownames(renamed), paste0("new_", colnames(renamed)))
  expect_warning(write_matrix_anndata_zarr(renamed, store, "layers/renamed"), "column names of the matrix are not the index of 'obs'")
  # the same names, or none, are quiet
  expect_no_warning(write_matrix_anndata_zarr(bp(m) * 2, store, "layers/same"))
  unnamed <- bp(m)
  dimnames(unnamed) <- NULL
  expect_no_warning(write_matrix_anndata_zarr(unnamed, store, "layers/unnamed"))
})

test_that("overwriting replaces a sparse matrix, also one that is read from the group", {
  m <- reference()
  store <- new_store("ad overwrite")
  write_matrix_anndata_zarr(bp(m), store)
  expect_error(write_matrix_anndata_zarr(bp(m) * 2, store), "already exists")
  same_matrix(open_matrix_anndata_zarr(store), Matrix::t(m))

  same_matrix(write_matrix_anndata_zarr(bp(m) * 2, store, overwrite = TRUE), Matrix::t(m) * 2)
  # the source is the group that is replaced
  same_matrix(write_matrix_anndata_zarr(open_matrix_anndata_zarr(store) * 2, store, overwrite = TRUE), Matrix::t(m) * 4)
  # a matrix of another shape does not fit the obs and var that are there; the old one stays
  expect_error(write_matrix_anndata_zarr(bp(m)[1:5, ], store, overwrite = TRUE), "has 14 entries")
  same_matrix(open_matrix_anndata_zarr(store), Matrix::t(m) * 4)
  expect_false(any(grepl("[.]writing|[.]old", list.files(store, recursive = TRUE, all.files = TRUE))))
  # the format of the matrix can change (csr to csc)
  same_matrix(write_matrix_anndata_zarr(t(as(m, "IterableMatrix")), store, overwrite = TRUE), Matrix::t(m))
  expect_identical(attrs(store, "X")[["encoding-type"]], "csc_matrix")
})

test_that("a group that is not a sparse AnnData matrix is not replaced", {
  m <- reference()
  store <- new_store("ad protected")
  write_matrix_anndata_zarr(bp(m), store)
  Rcppz5::z5_write(1:3, store, "dense")
  Rcppz5::z5_create_group(store, "plain")
  write_matrix_zarr(m, store, "native")
  for (group in c("dense", "plain", "native", "obs")) {
    expect_error(write_matrix_anndata_zarr(bp(m), store, group, overwrite = TRUE),
                 "does not hold a sparse AnnData matrix", info = group)
  }
  expect_identical(read(store, "dense"), 1:3)
  same_matrix(open_matrix_zarr(store, "native"), m)
  # and BPCells' layout is not overwritten by an AnnData matrix either
  expect_error(write_matrix_zarr(m, store, "X", overwrite = TRUE), "does not hold a matrix written by BPCells")
})

test_that("a failed write removes what it created, and only that", {
  m <- reference()
  store <- new_store("ad clean new")
  expect_error(write_matrix_anndata_zarr(bp(m), store, "layers/counts", codec = "nonsense"))
  expect_false(dir.exists(store))

  existing <- new_store("ad clean existing")
  write_matrix_anndata_zarr(bp(m), existing, "kept/X")
  before <- sort(list.files(existing, recursive = TRUE, all.files = TRUE))
  expect_error(write_matrix_anndata_zarr(bp(m), existing, "kept/new/deeper/X", codec = "nonsense"))
  expect_error(write_matrix_anndata_zarr(bp(m), existing, "other/X", codec = "nonsense"))
  expect_identical(sort(list.files(existing, recursive = TRUE, all.files = TRUE)), before)
  same_matrix(open_matrix_anndata_zarr(existing, "kept/X"), Matrix::t(m))

  # a source that cannot be decoded halfway
  source <- write_matrix_anndata_zarr(bp(m), existing, "src", chunk_size = 20L)
  writeBin(as.raw(c(1:3, 255, 254, 253, 1:30)), file.path(existing, "src", "data", "1"))
  expect_error(write_matrix_anndata_zarr(source, existing, "kept/X", overwrite = TRUE))
  expect_error(write_matrix_anndata_zarr(source, existing, "fresh"))
  expect_false(any(grepl("[.]writing|[.]old|fresh", list.files(existing, recursive = TRUE, all.files = TRUE))))
  same_matrix(open_matrix_anndata_zarr(existing, "kept/X"), Matrix::t(m))
})

test_that("consolidated metadata, which would not list the new matrix, is removed", {
  m <- reference()
  for (version in 2:3) {
    # an AnnData object, as zarr-python writes it
    store <- new_store(paste("ad consolidated", version))
    write_matrix_anndata_zarr(bp(m), store, zarr_format = version)
    add_consolidated(store, version)
    marker <- if (version == 3) text(store, "zarr.json") else text(store, ".zmetadata")
    expect_match(marker, "consolidated")

    write_matrix_anndata_zarr(bp(m) * 2, store, "layers/counts")
    if (version == 3) {
      expect_false(grepl("consolidated_metadata", text(store, "zarr.json")))
    } else {
      expect_false(file.exists(file.path(store, ".zmetadata")))
    }
    expect_identical(attrs(store, "")[["encoding-type"]], "anndata")
    same_matrix(open_matrix_anndata_zarr(store, "layers/counts"), Matrix::t(m) * 2)

    # an AnnData object inside a larger store: the root has the metadata
    root <- new_store(paste("ad consolidated root", version))
    table <- file.path(root, "tables", "table")
    Rcppz5::z5_create_group(root, "tables/table", zarr_format = version)
    add_consolidated(root, version)
    write_matrix_anndata_zarr(bp(m), table)
    if (version == 3) {
      expect_false(grepl("consolidated_metadata", text(root, "zarr.json")))
    } else {
      expect_false(file.exists(file.path(root, ".zmetadata")))
    }
    same_matrix(open_matrix_anndata_zarr(table), Matrix::t(m))
    expect_identical(attrs(root, "tables/table")[["encoding-type"]], "anndata")
  }
})

test_that("the zarr format is that of the store, 2 for a new one, in both writers", {
  m <- reference()
  anndata_new <- new_store("ad fmt new")
  write_matrix_anndata_zarr(bp(m), anndata_new)
  expect_true(file.exists(file.path(anndata_new, ".zgroup")))
  native_new <- new_store("fmt native new")
  write_matrix_zarr(m, native_new, "mat")
  expect_true(file.exists(file.path(native_new, ".zgroup")))

  store <- new_store("ad fmt v3")
  write_matrix_zarr(m, store, "native", zarr_format = 3L)
  write_matrix_zarr(m, store, "more")
  write_matrix_anndata_zarr(bp(m), store)
  for (key in c("native", "more", "X", "obs", "obs/_index", "X/data")) {
    expect_true(file.exists(file.path(store, key, "zarr.json")), info = key)
    expect_false(file.exists(file.path(store, key, ".zarray")), info = key)
  }
  # a format that is not the store's is an error, as before
  expect_error(write_matrix_anndata_zarr(bp(m), store, "layers/v2", zarr_format = 2L), "zarr v3")
  expect_false(dir.exists(file.path(store, "layers")))
})

test_that("arguments are checked", {
  m <- reference()
  store <- new_store("ad args")
  expect_error(write_matrix_anndata_zarr("not a matrix", store), "IterableMatrix")
  expect_error(write_matrix_anndata_zarr(bp(m), 1), "`path`")
  expect_error(write_matrix_anndata_zarr(bp(m), store, c("a", "b")), "`group`")
  expect_error(write_matrix_anndata_zarr(bp(m), store, ""), "must not be empty")
  expect_error(write_matrix_anndata_zarr(bp(m), store, "/"), "must not be empty")
  expect_error(write_matrix_anndata_zarr(bp(m), store, zarr_format = 4L), "`zarr_format`")
  expect_error(write_matrix_anndata_zarr(bp(m), store, overwrite = NA), "`overwrite`")
  expect_error(write_matrix_anndata_zarr(bp(m), store, buffer_size = -1), "`buffer_size`")
  expect_error(write_matrix_anndata_zarr(bp(m), store, chunk_size = 0), "`chunk_size`")
  expect_error(write_matrix_anndata_zarr(bp(m), store, level = 0), "`level`")
  expect_error(write_matrix_anndata_zarr(bp(m), store, "../X"))
  expect_false(dir.exists(store))
})

test_that("a store whose obs is in the legacy single-array format is refused", {
  m <- reference()
  store <- new_store("ad legacy")
  write_anndata_zarr(store, m, "csr")
  unlink(file.path(store, "obs"), recursive = TRUE)
  write_strings_v2(file.path(store, "obs"), rownames(m))
  expect_error(write_matrix_anndata_zarr(bp(m), store, "layers/counts"), "legacy")
  expect_false(dir.exists(file.path(store, "layers")))
})
