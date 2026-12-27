// MatrixLoader<double>, whose StoredMatrix this package compiles, multiplies by
// a dense matrix with two SIMD helpers that BPCells defines in its own library
// (BPCells/simd/dense-multiply.h). Another package cannot reach them, and a
// library with undefined symbols does not load, so this package defines them
// too, as plain loops. BPCells' own are about 1.1x to 1.5x faster on
// matrices read from disk; the results are the same.
//
// If BPCells changes these signatures, this package stops loading, with an
// error naming the symbol: update the copies here.

#include "bpcells_check.h"

#include <cstddef>
#include <cstdint>

#include <BPCells/simd/dense-multiply.h>

namespace BPCells::simd {

void denseMultiplyRightHelper(const uint32_t * row_data, const double * val_data, uint32_t count,
                              double * res, const double * B_row, uint32_t dim) {
    for(uint32_t e = 0; e < count; e++) {
        double * r = res + static_cast<size_t>(dim) * row_data[e];
        for(uint32_t d = 0; d < dim; d++) r[d] += val_data[e] * B_row[d];
    }
}

void denseMultiplyLeftHelper(const uint32_t * row_data, const double * val_data, uint32_t count,
                             double * res_col, const double * B, uint32_t dim) {
    for(uint32_t e = 0; e < count; e++) {
        const double * b = B + static_cast<size_t>(dim) * row_data[e];
        for(uint32_t d = 0; d < dim; d++) res_col[d] += val_data[e] * b[d];
    }
}

}
