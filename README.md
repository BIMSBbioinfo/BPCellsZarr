# BPCellsZarr

BPCellsZarr is an experimental package that opens matrices stored in **zarr** 
as [BPCells](https://github.com/bnprks/BPCells) matrices. It reads AnnData-zarr 
stores (zarr v2 and v3), without loading them into memory: the data stays in 
the store and is streamed in chunks when you use the matrix. It also writes BPCells 
matrices into zarr stores, the counterpart of `BPCells::write_matrix_hdf5()`.

## Installation

BPCellsZarr needs two other packages. [Rcppz5](https://github.com/BIMSBbioinfo/Rcppz5)
reads the zarr arrays, and BPCells provides the matrix. BPCellsZarr is built against the
C++ headers that BPCells installs for companion packages, which only the `companion_tools`
branch of [BIMSBbioinfo/BPCells](https://github.com/BIMSBbioinfo/BPCells/tree/companion_tools)
does:

```r
# install.packages("remotes")
remotes::install_github("BIMSBbioinfo/Rcppz5")
remotes::install_github("BIMSBbioinfo/BPCells/r", ref = "companion_tools")
remotes::install_local("path/to/BPCellsZarr")
```

The BPCells from CRAN, from bnprks' GitHub or from another branch of BPCells has no
such headers. Building BPCellsZarr against it stops with an error that says so and gives
the command above (`src/bpcells_check.h`); install BPCells that way first, then BPCellsZarr
again. Loading BPCellsZarr next to a BPCells that has lost its headers gives a warning.

A C++17 compiler is needed to build the package.

The example below also uses [anndataR](https://github.com/scverse/anndataR), which
ships a small zarr v3 AnnData store. It is on Bioconductor and is only needed to follow
the example:

```r
# install.packages("BiocManager")
BiocManager::install("anndataR")
```

## Usage

`open_matrix_anndata_zarr()` takes the path of the AnnData group, the one that holds
`X`, `obs` and `var`. As an example, anndataR ships `example_v3.zarr`, a small zarr v3
AnnData store (50 cells, 100 genes) as a zip file:

```r
library(BPCells)
library(BPCellsZarr)
library(anndataR)

zip <- system.file("extdata", "example_v3.zarr.zip", package = "anndataR")
unzip(zip, exdir = tempdir())
store <- file.path(tempdir(), "example_v3.zarr")

mat <- open_matrix_anndata_zarr(store)
mat
#> 100 x 50 IterableMatrix object with class AnnDataMatrixZarr
#>
#> Row names: Gene000, Gene001 ... Gene099
#> Col names: Cell000, Cell001 ... Cell049
#>
#> Data type: float
#> Storage order: column major
#>
#> Queued Operations:
#> 1. AnnData zarr matrix in store .../example_v3.zarr, group X
```

As in BPCells' own AnnData reader, genes (`var`) are the **rows** and cells (`obs`) are
the **columns**, the transpose of how AnnData shows `X` (50 cells x 100 genes here).
Row and column names come from the `var` and `obs` indices.

Use it like any BPCells matrix:

```r
dim(mat)
#> [1] 100  50

round(head(colSums(mat), 4), 2)   # BPCells::colSums, streamed from the store
#> Cell000 Cell001 Cell002 Cell003
#>   94.70   94.52   94.62   96.89

as(mat[1:4, 1:3], "dgCMatrix")    # a lazy subset, read into memory only now
#> 4 x 3 sparse Matrix of class "dgCMatrix"
#>           Cell000   Cell001   Cell002
#> Gene000 1.3469266 0.6892936 1.1073005
#> Gene001 1.0636960 .         0.6996704
#> Gene002 1.7479203 .         1.1073005
#> Gene003 0.6670749 0.6892936 0.6996704
```

### Other matrices in the store

`group` selects the matrix inside the store. `X` is the default. This store also keeps
its counts as a CSR layer and as a CSC layer, and both open:

```r
counts     <- open_matrix_anndata_zarr(store, group = "layers/counts")      # csr_matrix
csc_counts <- open_matrix_anndata_zarr(store, group = "layers/csc_counts")  # csc_matrix
```

The two give the same matrix, and both match the dense copy of the counts kept in the
store (`layers/dense_counts`). Only the way they are stored differs: a CSR layer is
read column-major and a CSC layer row-major (`BPCells::storage_order()` says which).

Dense layers are not supported yet:

```r
open_matrix_anndata_zarr(store, group = "layers/dense_counts")
#> Error: 'layers/dense_counts' is a dense array. BPCellsZarr reads sparse AnnData
#> matrices (csr_matrix and csc_matrix) so far.
```

### Convert to BPCells' format

Reading through zarr is convenient. For heavy repeated analysis you can copy the matrix
into BPCells' own compressed format once:

```r
local <- write_matrix_dir(mat, "example_bpcells")
```

### Write a matrix to zarr

`write_matrix_zarr()` is the zarr counterpart of `BPCells::write_matrix_hdf5()`: it writes
any BPCells matrix (or a `dgCMatrix`) into a group of a zarr store, and returns the matrix
opened from there, so the result can replace the input. `open_matrix_zarr()` opens it
again later.

```r
mat <- write_matrix_zarr(mat, "sample.zarr", "assays/counts")          # zarr v2, zlib
mat <- write_matrix_zarr(mat * 2, "sample.zarr", "assays/counts",      # replace it
                         overwrite = TRUE, codec = "zstd")
mat <- open_matrix_zarr("sample.zarr", "assays/counts")
```

The matrix is stored in BPCells' own layout (the arrays `index`, `val`, `idxptr`, `shape`,
`row_names`, `col_names` and `storage_order`, and a `version` attribute), unpacked, so
the arrays and their meaning are those of `write_matrix_hdf5(compress = FALSE)`. It is streamed, never
held in memory. The matrix goes into a temporary group first and is moved into place when it
is complete, so a failed or interrupted write leaves nothing behind and keeps the old matrix,
and overwriting a matrix with one computed from it is safe. Chunks hold 2^18 elements by
default: BPCells' HDF5 chunk of 1024 would make a zarr matrix slow, one file per chunk.
`?write_matrix_zarr` lists the codecs. A store holds one zarr version: `zarr_format` is
that of the store if there is one, and 2 for a new store.

### Write an AnnData store

`write_matrix_anndata_zarr()` is the counterpart of `BPCells::write_matrix_anndata_hdf5()`. It
writes the matrix as the sparse `X` of an AnnData store, which scanpy and anndata open
(`anndata.read_zarr()`), and returns it opened with `open_matrix_anndata_zarr()`. As in
BPCells, it is transposed on the way: BPCells has the features as rows, AnnData's `X` has
the observations as rows. The arrays are the same ones as above, streamed in the same way.

```r
mat <- write_matrix_anndata_zarr(mat, "sample.zarr", codec = "zstd")
# in Python: adata = anndata.read_zarr("sample.zarr")

# add a matrix to the store of an existing AnnData object
write_matrix_anndata_zarr(mat * 2, "sample.zarr", "layers/counts")
```

The store gets `X` as a `csr_matrix` (`csc_matrix` for a matrix that is row-major in BPCells), with 32-bit
indices and 64-bit pointers like scipy's, and, if they are not there, `obs` and `var` that hold the
index only (the names of the matrix, or `0`, `1`, ...) and the `anndata` encoding of the
store. An `obs` and `var` that are there are kept and checked against the matrix. Other
elements (columns of `obs`, `obsm`, `uns`) are not written. AnnData and SpatialData store a copy of the
metadata of everything in a store (consolidated metadata), which does not list what is added
afterwards, so a Python reader that trusts it would not see the new matrix: writing removes it
(Python's `zarr.consolidate_metadata()` makes it again).

## How it works

```
 zarr store ──► Rcppz5 ──► BPCellsZarr ──► BPCells
 (chunks)     reads and     three number    builds the matrix
              converts      streams         and runs the operations
```

A sparse matrix is three 1D arrays: `indices`, `data` and `indptr` in AnnData,
`index`, `val` and `idxptr` in BPCells' own layout.

1. **Rcppz5** opens each array once and reads any range of it into a plain buffer,
   converting the stored type when it safely can (an index that does not fit is an
   error, never a silent wrap). It keeps the last chunk it decoded, so BPCells' many
   small reads do not decompress the same chunk again. It also writes arrays, in pieces
   whose total length is not known in advance.
2. **BPCellsZarr** wraps the three arrays as number *sources* and builds a BPCells
   `StoredMatrix` from them, which it hands to R as an external pointer. To write, it
   walks BPCells' matrix loader column by column and appends to the three arrays.
3. **BPCells** takes the matrix from there and runs the operations on it.

BPCellsZarr is built against the C++ classes of BPCells (the headers BPCells installs for
companion packages), and talks to Rcppz5 through its plain-C header. Rcppz5 can be built
with C++20 and BPCells with C++17, and BPCells itself does not depend on zarr or Rcppz5 at
all.

A CSR matrix (the usual AnnData layout, one row per cell) is read as column-major for
the transposed matrix, and a CSC matrix is read as row-major, so no data is rearranged
on the way.

## Supported and not yet supported

| | |
|---|---|
| Sparse `csr_matrix` and `csc_matrix`, zarr v2 and v3 | supported |
| Any group in the store (`X`, `layers/...`, an AnnData object nested in a larger store) | supported |
| Names from `obs` and `var` (strings, nullable strings or numbers) | supported |
| Dense `X` | not yet (clear error) |
| Writing a BPCells matrix (`write_matrix_zarr()`), unpacked layout, zarr v2 and v3 | supported |
| BPCells' bit-packed matrices (`compress = TRUE`) | not read or written (zarr compresses the chunks itself) |
| Writing the sparse `X` of an AnnData store, or a layer of one (`write_matrix_anndata_zarr()`) | supported, with `obs` and `var` holding the index only |
| Writing the rest of an AnnData object (columns of `obs` and `var`, `obsm`, `uns`) | not supported |
| Remote stores (S3, GCS), zip stores | not yet |

Value types follow BPCells' HDF5 reader: unsigned integers up to 32 bits are
`uint32_t`, 64-bit floats and integers are `double`, and everything else (32-bit floats,
smaller signed integers) is `float`. BPCells has no operations on `uint64` matrices,
so those open but can do little.

If `obs` and `var` have the same length, no names are inferred because it is not clear
which axis is which; the matrix then has no dimnames.
