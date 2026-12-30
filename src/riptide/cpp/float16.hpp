#ifndef FLOAT16_HPP
#define FLOAT16_HPP

#include "third_party/half.hpp"

// Largest finite float16 value; used for saturation in scalar and SIMD kernels
#define RIPTIDE_FLOAT16_MAX 65504.0f

#if defined(__AVX__) && defined(__F16C__)
#include <immintrin.h>
#define RIPTIDE_FLOAT16_USE_SIMD 1
// Rounding mode for float32 -> float16 conversion in all SIMD kernels:
// round to nearest, ties to even
#define RIPTIDE_FLOAT16_ROUNDING _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC
#else
#define RIPTIDE_FLOAT16_USE_SIMD 0
#endif // defined(__AVX__) && defined(__F16C__)

namespace riptide {

// IEEE 754 half-precision floating point
using float16 = half_float::half;

static_assert(sizeof(float16) == 2, "float16 must be a 16-bit type");

} // namespace riptide

#endif // FLOAT16_HPP
