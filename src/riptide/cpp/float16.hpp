#ifndef FLOAT16_HPP
#define FLOAT16_HPP

#include "third_party/half.hpp"

#if defined(__AVX__) && defined(__F16C__)
#include <immintrin.h>
#define RIPTIDE_FLOAT16_USE_SIMD 1
// Round toward zero so finite overflow converts to the largest finite float16.
// This also truncates in-range values rather than rounding to nearest.
#define RIPTIDE_FLOAT16_ROUNDING (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC)
#else
#define RIPTIDE_FLOAT16_USE_SIMD 0
#endif // defined(__AVX__) && defined(__F16C__)

namespace riptide {

// IEEE 754 half-precision floating point
using float16 = half_float::half;

static_assert(sizeof(float16) == 2, "float16 must be a 16-bit type");

// Convert a 32-bit float to a 16-bit float with round-toward-zero, matching
// the SIMD rounding policy defined by RIPTIDE_FLOAT16_ROUNDING.
inline float16 float32_to_float16(float value) {
    return half_float::half_cast<float16, std::round_toward_zero>(value);
}

} // namespace riptide

#endif // FLOAT16_HPP
