# BPCellsZarr

BPCellsZarr is an experimental package that opens matrices stored in
**zarr** as [BPCells](https://github.com/bnprks/BPCells) matrices. It
reads AnnData-zarr stores (zarr v2 and v3), without loading them into
memory: the data stays in the store and is streamed in chunks when you
use the matrix.

## Installation

BPCellsZarr needs two other packages.
[Rcppz5](https://github.com/BIMSBbioinfo/Rcppz5) reads the zarr arrays,
and BPCells provides the matrix. BPCellsZarr needs a BPCells that has
the C interface for companion packages, which is on the `export-cpp-api`
branch of the fork for now:

``` r

# install.packages("remotes")
remotes::install_github("BIMSBbioinfo/Rcppz5")
remotes::install_github("Artur-man/BPCells/r", ref = "export-cpp-api")
remotes::install_local("path/to/BPCellsZarr")
```

A C++17 compiler is needed to build the package.

The example below also uses
[anndataR](https://github.com/scverse/anndataR), which ships a small
zarr v3 AnnData store. It is on Bioconductor and is only needed to
follow the example:

``` r

# install.packages("BiocManager")
BiocManager::install("anndataR")
```

## Usage

[`open_matrix_anndata_zarr()`](http://bioinformatics.mdc-berlin.de/BPCellsZarr/reference/open_matrix_anndata_zarr.md)
takes the path of the AnnData group, the one that holds `X`, `obs` and
`var`. As an example, anndataR ships `example_v3.zarr`, a small zarr v3
AnnData store (50 cells, 100 genes) as a zip file:

``` r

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

As in BPCells’ own AnnData reader, genes (`var`) are the **rows** and
cells (`obs`) are the **columns**, the transpose of how AnnData shows
`X` (50 cells x 100 genes here). Row and column names come from the
`var` and `obs` indices.

Use it like any BPCells matrix:

``` r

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

`group` selects the matrix inside the store. `X` is the default. This
store also keeps its counts as a CSR layer and as a CSC layer, and both
open:

``` r

counts     <- open_matrix_anndata_zarr(store, group = "layers/counts")      # csr_matrix
csc_counts <- open_matrix_anndata_zarr(store, group = "layers/csc_counts")  # csc_matrix
```

The two give the same matrix, and both match the dense copy of the
counts kept in the store (`layers/dense_counts`). Only the way they are
stored differs: a CSR layer is read column-major and a CSC layer
row-major
([`BPCells::storage_order()`](https://bnprks.github.io/BPCells/reference/IterableMatrix-methods.html)
says which).

Dense layers are not supported yet:

``` r

open_matrix_anndata_zarr(store, group = "layers/dense_counts")
#> Error: 'layers/dense_counts' is a dense array. BPCellsZarr reads sparse AnnData
#> matrices (csr_matrix and csc_matrix) so far.
```

### Convert to BPCells’ format

Reading through zarr is convenient. For heavy repeated analysis you can
copy the matrix into BPCells’ own compressed format once:

``` r

local <- write_matrix_dir(mat, "example_bpcells")
```

## How it works

     zarr store ──► Rcppz5 ──► BPCellsZarr ──► BPCells
     (chunks)     reads and     three number    builds the matrix
                  converts      streams         and runs the operations

An AnnData sparse matrix is three 1D arrays: `indices`, `data` and
`indptr`.

1.  **Rcppz5** opens each array once and reads any range of it into a
    plain buffer, converting the stored type when it safely can (an
    index that does not fit is an error, never a silent wrap). It keeps
    the last chunk it decoded, so BPCells’ many small reads do not
    decompress the same chunk again.
2.  **BPCellsZarr** wraps the three arrays as number *sources* and hands
    them to BPCells.
3.  **BPCells** takes them through a small C interface and builds an
    ordinary matrix.

The packages only share plain C function pointers, never C++ classes.
Because of that, Rcppz5 can be built with C++20 and BPCells with C++17,
and BPCells itself does not depend on zarr or Rcppz5 at all.

A CSR matrix (the usual AnnData layout, one row per cell) is read as
column-major for the transposed matrix, and a CSC matrix is read as
row-major, so no data is rearranged on the way.

## Supported and not yet supported

|  |  |
|----|----|
| Sparse `csr_matrix` and `csc_matrix`, zarr v2 and v3 | supported |
| Any group in the store (`X`, `layers/...`, an AnnData object nested in a larger store) | supported |
| Names from `obs` and `var` (strings, nullable strings or numbers) | supported |
| Dense `X` | not yet (clear error) |
| Writing zarr | not yet |
| Remote stores (S3, GCS), zip stores | not yet |

Value types follow BPCells’ HDF5 reader: unsigned integers up to 32 bits
are `uint32_t`, 64-bit floats and integers are `double`, and everything
else (32-bit floats, smaller signed integers) is `float`. BPCells has no
operations on `uint64` matrices, so those open but can do little.

If `obs` and `var` have the same length, no names are inferred because
it is not clear which axis is which; the matrix then has no dimnames.
