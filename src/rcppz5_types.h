// The Rcppz5 element type that goes with a C++ type, for reading and writing.
#ifndef BPCELLSZARR_RCPPZ5_TYPES_H
#define BPCELLSZARR_RCPPZ5_TYPES_H

#include <Rcppz5/c_api.h>

#include <cstdint>
#include <type_traits>

template <class T> constexpr Rcppz5_type rcppz5_type() {
    if constexpr (std::is_same_v<T, int32_t>) return RCPPZ5_INT32;
    else if constexpr (std::is_same_v<T, int64_t>) return RCPPZ5_INT64;
    else if constexpr (std::is_same_v<T, uint32_t>) return RCPPZ5_UINT32;
    else if constexpr (std::is_same_v<T, uint64_t>) return RCPPZ5_UINT64;
    else if constexpr (std::is_same_v<T, float>) return RCPPZ5_FLOAT32;
    else {
        static_assert(std::is_same_v<T, double>, "no Rcppz5 type for this element type");
        return RCPPZ5_FLOAT64;
    }
}

#endif
