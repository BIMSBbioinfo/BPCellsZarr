# BPCellsZarr: design

BPCellsZarr opens matrices stored in zarr, mainly AnnData-zarr
(`.h5ad`’s zarr twin), as BPCells `IterableMatrix` objects. Everything
BPCells does with a matrix (delayed transforms, stats,
`write_matrix_dir()`, `convert_matrix_type()`, …) then works on data
that stays in the zarr store.

It follows the suggestion of BPCells’ maintainer in
[bnprks/BPCells#139](https://github.com/bnprks/BPCells/issues/139): Zarr
support lives in a companion package, so BPCells’ build does not grow
(tensorstore needed cmake; z5 needs C++20 and optional codec libraries).

## Dependencies

                     BPCells                          Rcppz5
            (matrices, C++ headers)           (zarr / n5 reader, C interface)
                       ▲                                ▲
                       │ Imports, LinkingTo             │ Imports, LinkingTo
                       └───────────── BPCellsZarr ──────┘

- BPCells knows nothing about zarr or Rcppz5. Rcppz5 knows nothing about
  BPCells.
- BPCellsZarr is the only package that needs both. It is built as C++17
  and includes eight of the headers BPCells installs
  (`BPCells/matrixIterators/StoredMatrix.h` and what it needs, see
  below) and one plain-C header, `Rcppz5/c_api.h`: it compiles no z5 and
  links no codec libraries.
- The Rcppz5 boundary is a C struct of function pointers with a version
  and a size, so Rcppz5 and BPCellsZarr do not have to be built with the
  same headers.
- The BPCells boundary is BPCells’ own C++ classes (`BulkNumReader`,
  `NumReader`, `StringReader`, `StoredMatrix`), shared through the
  headers BPCells installs, as Ben Parks suggested in the issue above.
  BPCellsZarr builds a `StoredMatrix` itself and hands it to R as an
  external pointer; BPCells takes it from there. BPCells exports no
  function for this.

Not on CRAN: BPCellsZarr depends on Rcppz5, which is not either. Install
from r-universe or GitHub.

## Data flow

    open_matrix_anndata_zarr(path, group = "X")                       (R)
       Rcppz5::z5_attributes()  encoding-type (csr/csc), shape
       Rcppz5::z5_info()        dtype of X/data -> BPCells matrix type
       Rcppz5::z5_read()        obs/_index, var/_index -> dimnames
       -> AnnDataMatrixZarr (extends IterableMatrix; path, group, type, ...)

    iterate_matrix(<AnnDataMatrixZarr>)                      (R -> C++, per use)
       open 3 Rcppz5 handles (X/indices, X/data, X/indptr)   fresh per iteration
       wrap each as a BulkNumReader<T> (read() calls into Rcppz5)
       StoredMatrix<T>(readers, names)  -> external pointer to a MatrixLoader<T>

A fresh set of handles per `iterate_matrix()` is deliberate: BPCells
iterates a matrix many times, each from the start, and each iteration
needs its own read position and chunk cache.

### Sharing BPCells’ C++ classes

BPCells installs eight headers (`R_xptr_wrapper.h`,
`arrayIO/array_interfaces.h`, `arrayIO/bp128.h`,
`matrixIterators/{MatrixIterator,MatrixOps,MatrixStats,StoredMatrix}.h`
and `simd/dense-multiply.h`), which are links to the files BPCells
itself compiles, so there is one copy. BPCellsZarr lists BPCells and
RcppEigen in `LinkingTo`. What that costs, found while trying it:

- **Two functions are copied.** `MatrixLoader<double>`‘s default dense
  multiplication calls two SIMD helpers that exist only inside BPCells’
  library. The `StoredMatrix` compiled here has its own copy of that
  class and so needs them: without them the package does not load
  (`symbol not found`). They are defined, as plain loops, in
  `src/bpcells_simd_fallback.cpp`. The results are the same; dense
  multiplication of a zarr-backed matrix of doubles is somewhat slower
  than for BPCells’ own matrices (in memory 1.2x to 1.7x, much less when
  reading from disk). Nothing else is affected.
- **No guard against drift.** The class layout is shared, not
  negotiated. If BPCells adds or reorders a virtual method of
  `MatrixLoader`, a BPCellsZarr built against the old headers must be
  rebuilt; it does not notice. Rebuild BPCellsZarr whenever BPCells is
  updated. If BPCells changes the signature of one of the two helpers,
  BPCellsZarr stops loading.
- **A reader must follow BPCells’ rules.** For example
  `StringReader::get()` returns `NULL` past the last name, since the
  writers loop until they see it, and `BulkNumReader::load()` is never
  asked for more than remains.
- **Names are copied up front** (see below), because the reader outlives
  the call and runs on another thread.

## Matrix layout and types (mirrors BPCells’ own AnnData-HDF5 reader)

- `encoding-type` `csr_matrix` is stored row-major. BPCells wants
  column-major (CSC), so the stored matrix is opened as its transpose
  and [`t()`](https://rdrr.io/r/base/t.html) is applied at the R level
  (the `transpose` slot), exactly as `open_matrix_anndata_hdf5()`.
- Value type: unsigned integer (up to 32 bit) -\> `uint32_t`; uint64 -\>
  `uint64_t`; float64 and int64 -\> `double`; every other (float32,
  signed integers up to 32 bit) -\> `float`.
- `indices` are read as `uint32` and `indptr` as `uint64`. Rcppz5
  converts from the stored int32 / int64 and range-checks, so an index
  that does not fit is an error, never a wrap.
- Names: `obs` / `var` index arrays, matched to the matrix dimensions by
  length. If both have the same length no names are inferred (as in
  BPCells).
- An `obs` / `var` index can be a plain string array, a numeric array,
  or (newer AnnData, as in anndataR’s `example_v3.zarr`) a
  `nullable-string-array` group with `values` and `mask` arrays. For
  that last form the `values` are the names and the mask is not read: an
  index cannot have missing entries, and Rcppz5 does not read zarr v3
  `bool` arrays yet.
- Names must reach BPCells as plain character vectors. BPCells reads
  them on the worker thread that runs the matrix, and R builds the
  elements of a lazily converted vector
  ([`as.character()`](https://rdrr.io/r/base/character.html) of numbers,
  or Rcpp coercing a numeric vector) on first access: that allocates R
  memory off the main thread and corrupts R’s protect stack (seen as
  `stack imbalance` warnings and, once, as
  `R_Reprotect: only -3 protected items`). A real table with an int64
  `obs` index is how this showed up. BPCellsZarr converts index values
  to decimal strings itself (`sprintf("%.0f")`; `as.character(100000)`
  is `"1e+05"`), and `NamesReader` copies them into `std::string`s on
  the main thread, so nothing on the worker thread touches R.
- BPCells has no operations on `uint64` matrices (only `uint32`, `float`
  and `double` have `convert_matrix_*`). A `uint64` store opens and
  iterates, but most transforms and `as(, "dgCMatrix")` are unavailable.
  This is BPCells’ limit, it applies to its HDF5 reader as well.
- Row indices within a column are **not** required to be sorted in the
  store. Real tables often are not: 10x-derived tables store every row’s
  column indices in descending order (checked by decoding a blosc chunk
  directly, so it is the data, not the reader). BPCells puts rows in
  order when it converts a matrix (`as(, "dgCMatrix")`,
  `write_matrix_dir()`); both were checked on such a table and give a
  valid matrix identical to a sort-tolerant reference built from the raw
  arrays. Other operations on a matrix that is read unsorted have not
  been checked, and BPCells’ HDF5 reader has the same property for
  unsorted `.h5ad` files.

## Scope and phases

| Phase | What | Needs | Status |
|----|----|----|----|
| 1 | Read sparse AnnData-zarr (`csr_matrix`, `csc_matrix`), zarr v2 and v3 | BPCells headers (`xptr-cpp-route`), Rcppz5 buffer API | done: 105 test expectations, four real stores checked (6 expectations each), and anndataR’s `example_v3.zarr` opens |
| 2 | Dense `X` (a 2D zarr array) | N-D reads in BPCellsZarr, as BPCells does for dense HDF5 | not started (a dense `X` is a clear error today) |
| 3 | AnnData objects nested in a larger store (`tables/<name>/X`, layers, `obsm`) | Phase 1; a thin wrapper that locates the group | not started (any group, such as `layers/counts` or a table’s root, can already be opened with `group =`) |
| 4 | Writing (`write_matrix_anndata_zarr()`) | An append-style writer in Rcppz5, a `BulkNumWriter` over it, and the writer headers of BPCells installed too | not started |
| 5 | Remote stores (S3, GCS), zip stores | Rcppz5 (z5 has S3 handles; not wired) | not started |

Phases 1 to 3 only read. Writing is the largest open item: zarr has no
unlimited dimension, so a streaming writer cannot grow an array the way
BPCells’ HDF5 writer does and has to finalise the shape at the end.

## Testing

- Zarr fixtures are written from R (no Python needed), as in Rcppz5’s
  tests.
- A reference matrix is written as `csc` and `csr`, zarr v2 and v3, with
  different chunk sizes (smaller and larger than BPCells’ read size),
  then the opened matrix is compared with the original `dgCMatrix`.
- Operations through BPCells (`colSums`, a transform,
  `write_matrix_dir`) check that the matrix is a first-class
  `IterableMatrix`.
- Error cases: a dense `X` where sparse is expected, an unknown
  encoding, an index that does not fit 32 bits, a missing array.
- `BPCELLSZARR_TEST_STORE=<path to an AnnData group>` turns on a test
  that compares a real store with a reconstruction straight from the
  arrays, with Rcppz5 and Matrix only, and without BPCells.

## Open questions

- This is the route Ben Parks outlined: pass external pointers between
  the packages, with the base classes shared through `inst/include`. The
  first route tried, a small C interface in BPCells (`export-cpp-api`
  branch of the fork), needs one exported function but no shared class
  layout and has a version check; it is kept on that branch.
- Whether BPCells should install these headers upstream, or BPCellsZarr
  should carry a patch until it does.
- The headers are symbolic links. `R CMD build` and `R CMD INSTALL` turn
  them into files (checked on macOS); a Windows checkout without symlink
  support would not, and installing from a GitHub zip archive there
  needs a check.
