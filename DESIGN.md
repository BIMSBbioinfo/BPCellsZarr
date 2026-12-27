# BPCellsZarr: design

BPCellsZarr opens matrices stored in zarr, mainly AnnData-zarr (`.h5ad`'s
zarr twin), as BPCells `IterableMatrix` objects. Everything BPCells does with a matrix (delayed transforms, stats,
`write_matrix_dir()`, `convert_matrix_type()`, ...) then works on data that
stays in the zarr store.

It follows the suggestion of BPCells' maintainer in
[bnprks/BPCells#139](https://github.com/bnprks/BPCells/issues/139): Zarr
support lives in a companion package, so BPCells' build does not grow
(tensorstore needed cmake; z5 needs C++20 and optional codec libraries).

## Dependencies

```
                 BPCells                          Rcppz5
        (matrices, C++ headers)           (zarr / n5 reader, C interface)
                   ▲                                ▲
                   │ Imports, LinkingTo             │ Imports, LinkingTo
                   └───────────── BPCellsZarr ──────┘
```

- BPCells knows nothing about zarr or Rcppz5. Rcppz5 knows nothing about BPCells.
- BPCellsZarr is the only package that needs both. It is built as C++17 and
  includes eight of the headers BPCells installs (`BPCells/matrixIterators/StoredMatrix.h`
  and what it needs, see below) and one plain-C header, `Rcppz5/c_api.h`: it
  compiles no z5 and links no codec libraries.
- The Rcppz5 boundary is a C struct of function pointers with a version and a
  size, so Rcppz5 and BPCellsZarr do not have to be built with the same headers.
- The BPCells boundary is BPCells' own C++ classes (`BulkNumReader`,
  `NumReader`, `StringReader`, `StoredMatrix`), shared through the headers
  BPCells installs, as Ben Parks suggested in the issue above. BPCellsZarr
  builds a `StoredMatrix` itself and hands it to R as an external pointer;
  BPCells takes it from there. BPCells exports no function for this.

Not on CRAN: BPCellsZarr depends on Rcppz5, which is not either. Install from
r-universe or GitHub. BPCells has to be the `companion_tools` branch of BIMSBbioinfo/BPCells,
the one that installs the headers: `src/bpcells_check.h` is included first by
every source file and stops the build with that instruction when a header is
missing (BPCells from CRAN or from another branch), and `.onLoad()` warns if
the BPCells that is loaded has no headers any more.

## Data flow

```
open_matrix_anndata_zarr(path, group = "X")                       (R)
   Rcppz5::z5_attributes()  encoding-type (csr/csc), shape
   Rcppz5::z5_info()        dtype of X/data -> BPCells matrix type
   Rcppz5::z5_read()        obs/_index, var/_index -> dimnames
   -> AnnDataMatrixZarr (extends IterableMatrix; path, group, type, ...)

iterate_matrix(<AnnDataMatrixZarr>)                      (R -> C++, per use)
   open 3 Rcppz5 handles (X/indices, X/data, X/indptr)   fresh per iteration
   wrap each as a BulkNumReader<T> (read() calls into Rcppz5)
   StoredMatrix<T>(readers, names)  -> external pointer to a MatrixLoader<T>
```

A fresh set of handles per `iterate_matrix()` is deliberate: BPCells iterates
a matrix many times, each from the start, and each iteration needs its own
read position and chunk cache.

### Sharing BPCells' C++ classes

BPCells installs eight headers (`R_xptr_wrapper.h`, `arrayIO/array_interfaces.h`,
`arrayIO/bp128.h`, `matrixIterators/{MatrixIterator,MatrixOps,MatrixStats,StoredMatrix}.h`
and `simd/dense-multiply.h`), which are the files BPCells itself compiles
(they live in `r/inst/include/BPCells` on the `companion_tools` branch), so
there is one copy. BPCellsZarr lists BPCells and RcppEigen in
`LinkingTo`. What that costs, found while trying it:

- **Two functions are copied.** `MatrixLoader<double>`'s default dense
  multiplication calls two SIMD helpers that exist only inside BPCells' library.
  The `StoredMatrix` compiled here has its own copy of that class and so needs
  them: without them the package does not load (`symbol not found`). They are
  defined, as plain loops, in `src/bpcells_simd_fallback.cpp`. The results are
  the same; dense multiplication of a zarr-backed matrix of doubles is
  somewhat slower than for BPCells' own matrices (in memory 1.2x to 1.7x, much
  less when reading from disk). Nothing else is affected.
- **No guard against drift.** The class layout is shared, not negotiated. If
  BPCells adds or reorders a virtual method of `MatrixLoader`, a BPCellsZarr
  built against the old headers must be rebuilt; it does not notice. Rebuild
  BPCellsZarr whenever BPCells is updated. If BPCells changes the signature of
  one of the two helpers, BPCellsZarr stops loading.
- **A reader must follow BPCells' rules.** For example `StringReader::get()`
  returns `NULL` past the last name, since the writers loop until they see it,
  and `BulkNumReader::load()` is never asked for more than remains.
- **Names are copied up front** (see below), because the reader outlives the call
  and runs on another thread.

## Matrix layout and types (mirrors BPCells' own AnnData-HDF5 reader)

- `encoding-type` `csr_matrix` is stored row-major. BPCells wants column-major
  (CSC), so the stored matrix is opened as its transpose and `t()` is applied
  at the R level (the `transpose` slot), exactly as `open_matrix_anndata_hdf5()`.
- Value type: unsigned integer (up to 32 bit) -> `uint32_t`; uint64 ->
  `uint64_t`; float64 and int64 -> `double`; every other (float32, signed
  integers up to 32 bit) -> `float`.
- `indices` are read as `uint32` and `indptr` as `uint64`. Rcppz5 converts from
  the stored int32 / int64 and range-checks, so an index that does not fit is
  an error, never a wrap.
- Names: `obs` / `var` index arrays, matched to the matrix dimensions by
  length. If both have the same length no names are inferred (as in BPCells).
- An `obs` / `var` index can be a plain string array, a numeric array, or (newer
  AnnData, as in anndataR's `example_v3.zarr`) a `nullable-string-array` group with
  `values` and `mask` arrays. For that last form the `values` are the names and the
  mask is not read: an index cannot have missing entries, and Rcppz5 does not read
  zarr v3 `bool` arrays yet.
- Names must reach BPCells as plain character vectors. BPCells reads them on the
  worker thread that runs the matrix, and R builds the elements of a lazily
  converted vector (`as.character()` of numbers, or Rcpp coercing a numeric
  vector) on first access: that allocates R memory off the main thread and
  corrupts R's protect stack (seen as `stack imbalance` warnings and, once, as
  `R_Reprotect: only -3 protected items`). A real table with an
  int64 `obs` index is how this showed up. BPCellsZarr converts index
  values to decimal strings itself (`sprintf("%.0f")`; `as.character(100000)`
  is `"1e+05"`), and `NamesReader` copies them into `std::string`s on the main
  thread, so nothing on the worker thread touches R.
- BPCells has no operations on `uint64` matrices (only `uint32`, `float` and
  `double` have `convert_matrix_*`). A `uint64` store opens and iterates, but
  most transforms and `as(, "dgCMatrix")` are unavailable. This is BPCells'
  limit, it applies to its HDF5 reader as well.
- Row indices within a column are **not** required to be sorted in the store.
  Real tables often are not: 10x-derived tables store every row's column
  indices in descending order (checked by decoding a blosc chunk directly, so
  it is the data, not the reader). BPCells puts rows in order when it converts
  a matrix (`as(, "dgCMatrix")`, `write_matrix_dir()`); both were checked on
  such a table and give a valid matrix identical to a sort-tolerant reference
  built from the raw arrays.
  Other operations on a matrix that is read unsorted have not been checked,
  and BPCells' HDF5 reader has the same property for unsorted `.h5ad` files.

## Scope and phases

| Phase | What | Needs | Status |
| --- | --- | --- | --- |
| 1 | Read sparse AnnData-zarr (`csr_matrix`, `csc_matrix`), zarr v2 and v3 | BPCells headers (`xptr-cpp-route`), Rcppz5 buffer API | done: 105 test expectations, four real stores checked (6 expectations each), and anndataR's `example_v3.zarr` opens |
| 2 | Dense `X` (a 2D zarr array) | N-D reads in BPCellsZarr, as BPCells does for dense HDF5 | not started (a dense `X` is a clear error today) |
| 3 | AnnData objects nested in a larger store (`tables/<name>/X`, layers, `obsm`) | Phase 1; a thin wrapper that locates the group | not started (any group, such as `layers/counts` or a table's root, can already be opened with `group =`) |
| 4 | Writing: `write_matrix_zarr()` / `open_matrix_zarr()`, BPCells' own unpacked layout | Rcppz5's append writer; the shared `MatrixLoader` interface of BPCells | done: 349 test expectations; also read back by zarr-python 3.5 (v2 and v3, five codecs) |
| 4b | Writing an AnnData store (`write_matrix_anndata_zarr()`) | The same loop with AnnData's array names, plus `obs` and `var`; Rcppz5's `z5_drop_consolidated()` | done: 405 test expectations; read by anndata 0.11, 0.12 and 0.13 (zarr 2.18 and 3.x, v2 and v3), also when a layer is added to a store they wrote |
| 5 | Remote stores (S3, GCS), zip stores | Rcppz5 (z5 has S3 handles; not wired) | not started |

Phases 1 to 3 only read. Zarr has no unlimited dimension, so a streaming
writer cannot grow an array the way BPCells' HDF5 writer does: Rcppz5's append
writer keeps the shape on disk at 0 until `finalize()`, so an interrupted write
leaves a valid empty array, never a short one that looks complete.

### How writing works, and what it leaves out

- `src/zarr_write.cpp` walks BPCells' `MatrixLoader` (the shared header) column
  by column and appends to the arrays `index`, `val` and `idxptr`, sorting the
  entries of a column by row when a transform hands them out in another order. It
  does what `StoredMatrixWriter` does, without that class: it is not among the
  headers BPCells installs, and a copy compiled here does not load (a spike showed
  undefined symbols: `VecStringReader` for the unpacked writer, the BP128
  writers for the packed one, both defined only inside BPCells' library).
- **Bit-packed matrices are not written or read.** Packing needs BPCells' own
  code. The ways to get it would be a hook in BPCells that takes a writer or
  reader builder from another package (built as three exported R functions and
  about 70 lines of C++, but never tested and not kept, to leave BPCells' R API
  alone), or copying `bp128.cpp` and Highway here. Zarr compresses the chunks
  itself, so it was left out, but that has a measurable cost: a matrix of
  20000 x 3000 with 7.2 million integer counts (macOS, in-memory source) is
  10.2 MB packed (0.03 s to write), against 13.6 MB with blosc (lz4, byte
  shuffle; 0.15 s), 16.9 MB with zstd (0.30 s), 17.6 MB with zlib or gzip (1.8 s)
  and 60.8 MB with no compression (0.17 s). Also, a bit-packed matrix made
  elsewhere cannot be opened, and the error says so.
- The loop runs on the R thread and checks for interrupts as it goes, unlike
  BPCells' own writers, which run on a worker thread: there is no R thread-safety
  issue with the names and no `run_with_R_interrupt_check` to share.
- The matrix is written into a temporary group next to the target and moved into
  place when complete. A failure or interrupt removes it, and also the store and
  the groups on the way if the write created them. `overwrite = TRUE` replaces only
  a group that holds a BPCells matrix, by renaming the old one aside first.
- BPCells' HDF5 chunk size of 1024 is a poor default here, since each chunk is a
  file: in the reader benchmark, chunks of 4096 elements were 2.6 times slower to
  scan and about 12 times slower for random subsets of cells; writing the matrix
  above with zstd took 2.05 s at 1024 elements and 0.30 s at 2^18. The default is
  2^18 elements.
- **The AnnData writer is the same loop** with three differences, selected by a flag of
  `zarr_write_matrix_cpp()`: the arrays are `indices` (int32, which is what scipy
  uses; a matrix with row indices of 2^31 or more is refused), `data` and `indptr`
  (int64), and nothing else is written by the C++ code. R then sets `shape`,
  `encoding-type` (`csr_matrix` or `csc_matrix`, by the orientation the matrix has
  after the transpose) and `encoding-version` on the group, as the last step before
  it is moved into place. It is as fast as the native writer and the files are the
  same size (20000 x 3000, 7.2 million counts: zlib 1.7 s and 17.4 MB, zstd 0.26 s
  and 14.8 MB, blosc 0.14 s and 14.9 MB).
- `obs` and `var` are written only if they are missing, as BPCells' HDF5 writer does,
  with `_index` as the only column (an empty `column-order`). They go through the
  same temporary-group-then-rename step as `X`, and all are moved in together or not
  at all. If they are there, their lengths must match (an error) and their names
  should (a warning). The root group gets the `anndata` encoding and the groups
  on the way to `layers/...` get the `dict` encoding, unless they are there.
- **Consolidated metadata.** anndata and SpatialData with zarr-python 3 write the
  metadata of the whole hierarchy into the root `zarr.json`. A group added later is not in it,
  and `anndata.read_zarr()` does not see it: adding `layers/counts` to a store
  written by anndata 0.13 gave `list(adata.layers) == [None]`. For zarr v2
  stores of anndata 0.11 there is no such file and the layer was visible. The writer
  removes the copy from the group and from the groups above it
  (`Rcppz5::z5_drop_consolidated()`), after which readers list the directories, and
  warns if that fails.
- The zarr format defaults to that of the store (`NULL`), because modern anndata
  writes v3 and `zarr_format = 2` against such a store is an error.
- The default codec is zlib (gzip for v3) because every zarr reader has it. It is
  also the slowest (see the numbers above): `codec = "zstd"` or `"blosc"` is 6 to 12
  times faster to write and smaller, for readers that have them.

## Testing

- Zarr fixtures are written from R (no Python needed), as in Rcppz5's tests.
- A reference matrix is written as `csc` and `csr`, zarr v2 and v3, with
  different chunk sizes (smaller and larger than BPCells' read size), then the
  opened matrix is compared with the original `dgCMatrix`.
- Operations through BPCells (`colSums`, a transform, `write_matrix_dir`) check
  that the matrix is a first-class `IterableMatrix`.
- Error cases: a dense `X` where sparse is expected, an unknown encoding, an
  index that does not fit 32 bits, a missing array.
- `BPCELLSZARR_TEST_STORE=<path to an AnnData group>` turns on a test that
  compares a real store with a reconstruction straight from the arrays, with
  Rcppz5 and Matrix only, and without BPCells.

## Open questions

- This is the route Ben Parks outlined: pass external pointers between the
  packages, with the base classes shared through `inst/include`. The first route
  tried, a small C interface in BPCells (an `export-cpp-api` branch, not part of `companion_tools`),
  needs one exported function but no shared class layout and has a version
  check; it is kept on that branch.
- Whether BPCells should install these headers upstream, or BPCellsZarr should
  carry a patch until it does.
- On the `companion_tools` branch the headers are real files in
  `r/inst/include/BPCells`, so a Windows checkout or a GitHub zip archive does
  not depend on symbolic links (the per-file links of the `xptr-cpp-route`
  branch did, on checkout).
