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
            (matrices, C interface)           (zarr / n5 reader, C interface)
                       ▲                                ▲
                       │ Imports, LinkingTo             │ Imports, LinkingTo
                       └───────────── BPCellsZarr ──────┘

- BPCells knows nothing about zarr or Rcppz5. Rcppz5 knows nothing about
  BPCells.
- BPCellsZarr is the only package that needs both. It is built as C++17
  and includes only two plain-C headers, `BPCells/c_api.h` and
  `Rcppz5/c_api.h`: it compiles no z5 and links no codec libraries.
- Neither boundary shares C++ classes. A boundary is a C struct of
  function pointers with a version and a size, so the three packages do
  not have to be built with the same headers, and nothing depends on
  vtable layout or template instantiations across shared libraries.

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
       wrap each as a BPCells_num_source (callbacks into Rcppz5's read())
       BPCells_api->make_csc_matrix(...)  -> external pointer to a MatrixLoader<T>

A fresh set of handles per `iterate_matrix()` is deliberate: BPCells
iterates a matrix many times, each from the start, and each iteration
needs its own read position and chunk cache.

### Why callbacks and not shared C++ classes

The alternative is to export BPCells’ headers and let BPCellsZarr derive
from `BPCells::ReaderBuilder`. That makes the companion depend on the
exact layout of BPCells’ virtual classes and on which of its templates
are compiled where. A source that is “a stream of `uint32` with
`size()`, [`seek()`](https://rdrr.io/r/base/seek.html) and
[`load()`](https://rdrr.io/r/base/load.html)” is all `StoredMatrix`
needs, and one indirect call per
[`load()`](https://rdrr.io/r/base/load.html) (thousands of elements)
costs nothing. The interface can grow by appending fields.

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
  is `"1e+05"`), and BPCells’ C interface also copies names on the main
  thread.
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
| 1 | Read sparse AnnData-zarr (`csr_matrix`, `csc_matrix`), zarr v2 and v3 | BPCells C interface (`export-cpp-api`), Rcppz5 buffer API | done: 105 test expectations, four real stores checked (6 expectations each), and anndataR’s `example_v3.zarr` opens |
| 2 | Dense `X` (a 2D zarr array) | N-D reads in BPCellsZarr, as BPCells does for dense HDF5 | not started (a dense `X` is a clear error today) |
| 3 | AnnData objects nested in a larger store (`tables/<name>/X`, layers, `obsm`) | Phase 1; a thin wrapper that locates the group | not started (any group, such as `layers/counts` or a table’s root, can already be opened with `group =`) |
| 4 | Writing (`write_matrix_anndata_zarr()`) | An append-style writer in Rcppz5 and a matching *sink* interface in BPCells | not started |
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

- Ben has said he plans his own interop change for BPCells. The C
  interface here is a proposal on the `export-cpp-api` branch of the
  fork; if his design differs, only the thin glue in `src/` changes.
- Whether BPCells should accept this interface upstream, or BPCellsZarr
  should carry a patch until it does.
