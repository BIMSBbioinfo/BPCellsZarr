# BPCellsZarr

BPCellsZarr opens matrices stored in **zarr** as [BPCells](https://github.com/bnprks/BPCells)
matrices. It reads AnnData-zarr stores (zarr v2 and v3), including the tables inside
SpatialData `.zarr` stores, without loading them into memory: the data stays in the
store and is streamed in chunks when you use the matrix.

```r
library(BPCellsZarr)

mat <- open_matrix_anndata_zarr("visium.zarr/tables/table")
```

The result is a normal BPCells matrix, so everything BPCells does with a matrix works
on it: delayed transforms, `colSums()`, subsetting, conversion to BPCells' own on-disk
format, and the tools built on BPCells.

## Installation

BPCellsZarr needs two other packages. [Rcppz5](https://github.com/BIMSBbioinfo/Rcppz5)
reads the zarr arrays, and BPCells provides the matrix. BPCellsZarr needs a BPCells that
has the C interface for companion packages, which is on the `export-cpp-api` branch
of the fork for now:

```r
# install.packages("remotes")
remotes::install_github("BIMSBbioinfo/Rcppz5")
remotes::install_github("Artur-man/BPCells/r", ref = "export-cpp-api")
remotes::install_local("path/to/BPCellsZarr")
```

A C++17 compiler is needed to build the package.

## Usage

`open_matrix_anndata_zarr()` takes the path of the AnnData group, the one that holds
`X`, `obs` and `var`. For a SpatialData store that is `<store>.zarr/tables/<name>`.

```r
library(BPCells)
library(BPCellsZarr)

mat <- open_matrix_anndata_zarr("visium.zarr/tables/table")
mat
#> 31053 x 6484 IterableMatrix object with class AnnDataMatrixZarr
#>
#> Row names: Xkr4, Gm1992 ... CAAA01147332.1
#> Col names: AAACAAGTATCTCCCA-1, AAACACCAATAACTGC-1 ... TTGTTTGTGTAAATTC-1
#>
#> Data type: float
#> Storage order: column major
#>
#> Queued Operations:
#> 1. AnnData zarr matrix in store .../visium.zarr/tables/table, group X
```

As in BPCells' own AnnData reader, genes (`var`) are the **rows** and cells (`obs`) are
the **columns**, the transpose of how AnnData shows `X`. Row and column names come from
the `var` and `obs` indices.

Use it like any BPCells matrix:

```r
dim(mat)
#> [1] 31053  6484

head(rowSums(mat), 3)         # BPCells::rowSums, streamed from the store
#>    Xkr4  Gm1992 Gm37381
#>    1684       4       1

small <- mat[1:5, 1:3]        # a lazy subset, nothing is read yet
as(small, "dgCMatrix")        # now it is read, as a sparse matrix in memory
#> 5 x 3 sparse Matrix of class "dgCMatrix"
#>         AAACAAGTATCTCCCA-1 AAACACCAATAACTGC-1 AAACAGAGCGACTCCT-1
#> Xkr4                     2                  .                  .
#> Gm1992                   .                  .                  .
#> Gm37381                  .                  .                  .
#> Rp1                      .                  .                  .
#> Sox17                    .                  .                  .
```

### Other matrices in the store

`group` selects the matrix inside the store. `X` is the default; layers work the same
way:

```r
counts <- open_matrix_anndata_zarr("visium.zarr/tables/table", group = "layers/counts")
```

### Convert to BPCells' format

Reading through zarr is convenient. For heavy repeated analysis you can copy the matrix
into BPCells' own compressed format once:

```r
local <- write_matrix_dir(mat, "visium_bpcells")
```

## How it works

```
 zarr store ──► Rcppz5 ──► BPCellsZarr ──► BPCells
 (chunks)     reads and     three number    builds the matrix
              converts      streams         and runs the operations
```

An AnnData sparse matrix is three 1D arrays: `indices`, `data` and `indptr`.

1. **Rcppz5** opens each array once and reads any range of it into a plain buffer,
   converting the stored type when it safely can (an index that does not fit is an
   error, never a silent wrap). It keeps the last chunk it decoded, so BPCells' many
   small reads do not decompress the same chunk again.
2. **BPCellsZarr** wraps the three arrays as number *sources* and hands them to BPCells.
3. **BPCells** takes them through a small C interface and builds an ordinary matrix.

The packages only share plain C function pointers, never C++ classes. Because of that,
Rcppz5 can be built with C++20 and BPCells with C++17, and BPCells itself does not
depend on zarr or Rcppz5 at all.

A CSR matrix (the usual AnnData layout, one row per cell) is read as column-major for
the transposed matrix, and a CSC matrix is read as row-major, so no data is rearranged
on the way.

## Supported and not yet supported

| | |
|---|---|
| Sparse `csr_matrix` and `csc_matrix`, zarr v2 and v3 | supported |
| Any group in the store (`X`, `layers/...`, a SpatialData table) | supported |
| Names from `obs` and `var` (strings or numbers) | supported |
| Dense `X` | not yet (clear error) |
| Writing zarr | not yet |
| Remote stores (S3, GCS), zip stores | not yet |

Value types follow BPCells' HDF5 reader: unsigned integers up to 32 bits are
`uint32_t`, 64-bit floats and integers are `double`, and everything else (32-bit floats,
smaller signed integers) is `float`. BPCells has no operations on `uint64` matrices,
so those open but can do little.

If `obs` and `var` have the same length, no names are inferred because it is not clear
which axis is which; the matrix then has no dimnames.

## Testing

```r
devtools::test()
```

The tests write small zarr stores from R, so no Python is needed. To also compare a real
store with a reconstruction made straight from its arrays, point an environment variable
at an AnnData group:

```r
Sys.setenv(BPCELLSZARR_TEST_STORE = "visium.zarr/tables/table")
devtools::test(filter = "real-store")
```

See `DESIGN.md` for the design decisions behind the package.

## License

MIT
