# Write small AnnData-zarr stores from R (zarr v2 and v3), so the tests need
# no Python. A matrix `m` is the AnnData X: observations in rows.

# --- encoding numbers as little-endian bytes ------------------------------------
# Little-endian bytes of whole numbers, built by arithmetic: R integers cannot hold -2^31
le_byte <- function(v, k) (v %/% 256^k) %% 256
u32_bytes <- function(x) {   # 0 <= x < 2^32
  as.raw(as.vector(rbind(le_byte(x, 0), le_byte(x, 1), le_byte(x, 2), le_byte(x, 3))))
}
int64_bytes <- function(x) {   # whole numbers 0 <= x < 2^53
  lo <- x %% 2^32
  hi <- (x - lo) / 2^32
  as.raw(as.vector(rbind(
    le_byte(lo, 0), le_byte(lo, 1), le_byte(lo, 2), le_byte(lo, 3),
    le_byte(hi, 0), le_byte(hi, 1), le_byte(hi, 2), le_byte(hi, 3)
  )))
}

# zarr v2 dtype -> zarr v3 data_type, element size, and the encoder
zarr_types <- list(
  "<f4" = list(v3 = "float32", size = 4, enc = function(x) writeBin(as.numeric(x), raw(), size = 4)),
  "<f8" = list(v3 = "float64", size = 8, enc = function(x) writeBin(as.numeric(x), raw(), size = 8)),
  "<i4" = list(v3 = "int32", size = 4, enc = function(x) writeBin(as.integer(x), raw(), size = 4)),
  "<i8" = list(v3 = "int64", size = 8, enc = int64_bytes),
  "<u4" = list(v3 = "uint32", size = 4, enc = u32_bytes),
  "|u1" = list(v3 = "uint8", size = 1, enc = function(x) writeBin(as.integer(x), raw(), size = 1)),
  "|b1" = list(v3 = "bool", size = 1, enc = function(x) as.raw(as.integer(x)))
)

json_vec <- function(x) paste0("[", paste(x, collapse = ", "), "]")

# --- arrays ---------------------------------------------------------------------
# Chunks are padded with zero bytes, like zarr pads edge chunks.
chunk_pieces <- function(bytes, n, chunks, size) {
  lapply(seq_len(ceiling(n / chunks)) - 1, function(k) {
    from <- k * chunks * size + 1
    piece <- bytes[from:min(from + chunks * size - 1, length(bytes))]
    c(piece, raw(chunks * size - length(piece)))
  })
}

write_array_v2 <- function(dir, x, dtype, chunks, zlib = FALSE) {
  type <- zarr_types[[dtype]]
  n <- length(x)
  dir.create(dir, recursive = TRUE)
  writeLines(sprintf(
    '{"zarr_format": 2, "shape": [%d], "chunks": [%d], "dtype": "%s", "compressor": %s, "fill_value": 0, "order": "C", "filters": null}',
    n, chunks, dtype, if (zlib) '{"id": "zlib", "level": 1}' else "null"
  ), file.path(dir, ".zarray"))
  pieces <- chunk_pieces(type$enc(x), n, chunks, type$size)
  for (k in seq_along(pieces)) {
    piece <- if (zlib) memCompress(pieces[[k]], "gzip") else pieces[[k]]
    writeBin(piece, file.path(dir, as.character(k - 1)))
  }
}

write_array_v3 <- function(dir, x, dtype, chunks) {
  type <- zarr_types[[dtype]]
  n <- length(x)
  dir.create(file.path(dir, "c"), recursive = TRUE)
  writeLines(sprintf(
    '{"zarr_format": 3, "node_type": "array", "shape": [%d], "data_type": "%s", "chunk_grid": {"name": "regular", "configuration": {"chunk_shape": [%d]}}, "chunk_key_encoding": {"name": "default", "configuration": {"separator": "/"}}, "fill_value": 0, "codecs": [{"name": "bytes", "configuration": {"endian": "little"}}], "attributes": {}}',
    n, type$v3, chunks
  ), file.path(dir, "zarr.json"))
  pieces <- chunk_pieces(type$enc(x), n, chunks, type$size)
  for (k in seq_along(pieces)) writeBin(pieces[[k]], file.path(dir, "c", as.character(k - 1)))
}

# a 1D array of variable-length UTF-8 strings in one chunk (numcodecs' vlen-utf8)
write_strings_v2 <- function(dir, x) {
  dir.create(dir, recursive = TRUE)
  writeLines(sprintf(
    '{"zarr_format": 2, "shape": [%d], "chunks": [%d], "dtype": "|O", "compressor": null, "fill_value": 0, "order": "C", "filters": [{"id": "vlen-utf8"}]}',
    length(x), length(x)
  ), file.path(dir, ".zarray"))
  bytes <- writeBin(length(x), raw(), size = 4)
  for (s in x) {
    r <- charToRaw(enc2utf8(s))
    bytes <- c(bytes, writeBin(length(r), raw(), size = 4), r)
  }
  writeBin(bytes, file.path(dir, "0"))
}

# --- groups ---------------------------------------------------------------------
write_group <- function(dir, attrs = "{}", version = 2) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (version == 2) {
    writeLines('{"zarr_format": 2}', file.path(dir, ".zgroup"))
    writeLines(attrs, file.path(dir, ".zattrs"))
  } else {
    writeLines(sprintf('{"zarr_format": 3, "node_type": "group", "attributes": %s}', attrs),
               file.path(dir, "zarr.json"))
  }
}

write_dataframe_index <- function(store, axis, names) {   # zarr v2 only
  write_group(file.path(store, axis),
              '{"_index": "_index", "column-order": [], "encoding-type": "dataframe", "encoding-version": "0.2.0"}')
  write_strings_v2(file.path(store, axis, "_index"), names)
}

# An index in AnnData's newer "nullable-string-array" encoding: a group holding
# the strings and a mask of missing entries (all FALSE for an index). zarr v2.
write_nullable_index <- function(store, axis, names) {
  index <- file.path(store, axis, "_index")
  unlink(index, recursive = TRUE)
  write_group(index, '{"na-value": "NaN", "encoding-type": "nullable-string-array", "encoding-version": "0.1.0"}')
  write_strings_v2(file.path(index, "values"), names)
  write_array_v2(file.path(index, "mask"), rep(FALSE, length(names)), "|b1", chunks = length(names))
}

# The sparse matrix `m` (a dgCMatrix, obs x var) as the AnnData group `group`
# of the store `store`. `format` is "csc" or "csr"; the dtypes are zarr v2
# dtypes ("<f4", "<f8", "<i4", "<i8", "<u4", "|u1"). With `names`, obs and var
# get string indices (zarr v2 only).
write_anndata_zarr <- function(store, m, format = c("csc", "csr"), version = 2, group = "X",
                               data_dtype = "<f4", index_dtype = "<i4", indptr_dtype = "<i4",
                               chunks = 5, zlib = FALSE, names = TRUE,
                               encoding = NULL, shape = dim(m)) {
  format <- match.arg(format)
  stopifnot(version %in% c(2, 3), !(names && version == 3))
  if (format == "csc") {
    index <- m@i; indptr <- m@p; data <- m@x
  } else {
    r <- as(m, "RsparseMatrix")
    index <- r@j; indptr <- r@p; data <- r@x
  }
  if (is.null(encoding)) encoding <- paste0(format, "_matrix")
  write_group(store, version = version)
  dir <- file.path(store, group)
  write_group(dir, sprintf('{"encoding-type": "%s", "encoding-version": "0.1.0", "shape": %s}',
                           encoding, json_vec(shape)), version)
  writer <- if (version == 2) function(name, x, dtype) write_array_v2(file.path(dir, name), x, dtype, chunks, zlib)
            else function(name, x, dtype) write_array_v3(file.path(dir, name), x, dtype, chunks)
  writer("data", data, data_dtype)
  writer("indices", index, index_dtype)
  writer("indptr", indptr, indptr_dtype)
  if (names) {
    write_dataframe_index(store, "obs", rownames(m))
    write_dataframe_index(store, "var", colnames(m))
  }
  invisible(store)
}

# A random sparse matrix with float32-exact values and names
random_anndata_matrix <- function(n_obs = 25, n_var = 14, density = 0.3, counts = FALSE, seed = 1) {
  set.seed(seed)
  m <- Matrix::rsparsematrix(n_obs, n_var, density)
  m@x <- if (counts) as.numeric(rpois(length(m@x), 3) + 1) else {
    v <- round(m@x * 4) / 4
    ifelse(v == 0, 0.25, v)
  }
  rownames(m) <- paste0("cell_", seq_len(n_obs))
  colnames(m) <- paste0("gène_", seq_len(n_var))
  as(m, "CsparseMatrix")
}

new_store <- function(name) {
  path <- file.path(tempdir(), paste0(name, ".zarr"))
  unlink(path, recursive = TRUE)
  path
}
