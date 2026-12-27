// Every source file of this package includes this header first.
//
// BPCellsZarr is built against the C++ headers that BPCells installs for other
// packages (include/BPCells, found through `LinkingTo: BPCells`). Only the
// `companion_tools` branch of BIMSBbioinfo/BPCells installs them: the BPCells on
// CRAN, on bnprks' GitHub, or from another branch has none, or has a different
// set. Without this check the build stops at the first
// `#include <BPCells/...>` with "file not found", which does not say why.
//
// If this fails, reinstall BPCells and then BPCellsZarr:
//   remotes::install_github("BIMSBbioinfo/BPCells/r", ref = "companion_tools")
//
// The list is the set of BPCells headers this package includes, directly or
// through another one. Add a header here when a source file starts using it.

#ifndef BPCELLSZARR_BPCELLS_CHECK_H
#define BPCELLSZARR_BPCELLS_CHECK_H

#ifndef __has_include
#error "BPCellsZarr needs a C++17 compiler (one that has __has_include)."
#endif

#if !__has_include(<BPCells/R_xptr_wrapper.h>) || \
    !__has_include(<BPCells/arrayIO/array_interfaces.h>) || \
    !__has_include(<BPCells/matrixIterators/MatrixIterator.h>) || \
    !__has_include(<BPCells/matrixIterators/StoredMatrix.h>) || \
    !__has_include(<BPCells/simd/dense-multiply.h>)
#error "BPCellsZarr: the BPCells that is installed does not provide the C++ headers (include/BPCells) that this package is built against."
#error "BPCells has to be installed from the companion_tools branch of BIMSBbioinfo/BPCells, which installs them. Reinstall BPCells, then BPCellsZarr:"
#error "  remotes::install_github('BIMSBbioinfo/BPCells/r', ref = 'companion_tools')"
#endif

#endif
