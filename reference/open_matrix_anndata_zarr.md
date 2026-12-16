# Open an AnnData matrix stored in zarr as a BPCells matrix

Reads a sparse matrix (`csr_matrix` or `csc_matrix`) from an AnnData
zarr store, zarr v2 or v3, without loading it: the result is a BPCells
`IterableMatrix` whose data stays in the store and is streamed when the
matrix is used. Everything BPCells does with a matrix works on it:
delayed transforms, statistics,
[`BPCells::write_matrix_dir()`](https://bnprks.github.io/BPCells/reference/matrix_io.html)
to convert it to BPCells' own format, and so on.

## Usage

``` r
open_matrix_anndata_zarr(path, group = "X", buffer_size = 16384L)
```

## Arguments

- path:

  Path of the AnnData zarr store: the group that holds `X`, `obs` and
  `var`. For an AnnData object nested in a larger store that is, for
  example, `"sample.zarr/tables/table"`.

- group:

  Path of the matrix inside the store: `"X"`, `"layers/counts"`, and so
  on.

- buffer_size:

  Number of entries of each array kept in memory while the matrix is
  iterated.

## Value

An `IterableMatrix` with `var` as rows and `obs` as columns. Row and
column names are taken from the `var` and `obs` indices when they match
the matrix dimensions.

## Details

As with
[`BPCells::open_matrix_anndata_hdf5()`](https://bnprks.github.io/BPCells/reference/open_matrix_anndata_hdf5.html),
the matrix has the features (`var`) as rows and the observations (`obs`)
as columns, the transpose of how AnnData presents `X`.

The value type follows BPCells' reader for HDF5: unsigned integers up to
32 bits are `uint32_t`, 64-bit unsigned integers `uint64_t`, 64-bit
floats and integers `double`, anything else (32-bit floats, signed
integers up to 32 bits) `float`. Row and column indices are read as
32-bit and 64-bit unsigned integers; one that does not fit is an error,
not a silent wrap.

## Examples

``` r
if (FALSE) { # \dontrun{
mat <- open_matrix_anndata_zarr("sample.zarr/tables/table")
BPCells::colSums(mat)
BPCells::write_matrix_dir(mat, "sample_bpcells")
} # }
```
