#ifndef RUNNING_MEDIAN_HPP
#define RUNNING_MEDIAN_HPP

#include <algorithm>
#include <cstddef> // size_t
#include <stdexcept>
#include <utility>
#include <vector>

namespace riptide {
namespace detail {

/** Partition the inclusive range around the selected pivot. */
inline size_t
quickselect_partition(float *__restrict__ data, size_t start, size_t end, size_t ipiv) {
    const float pivot = data[ipiv];

    // Temporarily place pivot at the end
    std::swap(data[ipiv], data[end]);

    // Place all elements strictly smaller than pivot value in front
    size_t j = start;
    for (size_t i = start; i < end; ++i) {
        if (data[i] < pivot) {
            std::swap(data[i], data[j]);
            ++j;
        }
    }

    // Place pivot in j-th position (where it belongs)
    std::swap(data[j], data[end]);
    return j;
}

/** Return the n-th element in `data` within the inclusive range `[start, end]`. */
inline float quickselect(float *__restrict__ data, size_t start, size_t end, size_t n) {
    if (start == end)
        return data[start];

    // NOTE: Using end as pivot index is fastest
    const size_t j = quickselect_partition(data, start, end, end);

    if (j == n)
        return data[j];

    else if (j < n)
        return quickselect(data, j + 1, end, n);

    else // j > n
        return quickselect(data, start, j - 1, n);
}

/** Maintain a fixed-width window and compute its median. */
class RunningMedian {
  private:
    const size_t width;

    // Ring buffer
    std::vector<float> ring;
    size_t writepos;

    // Temporary buffer for locating median
    std::vector<float> buffer;

    void ringbuf_push(float val) {
        ring[writepos] = val;
        ++writepos;
        if (writepos >= width)
            writepos = 0;
    }

  public:
    RunningMedian(size_t width)
        : width(width), ring(width), writepos(0), buffer(width) {}

    float push(float val) {
        // insert new value into ring buffer
        ringbuf_push(val);

        // copy ring buffer to quickselect buffer
        std::copy(ring.begin(), ring.end(), buffer.begin());

        // return new median
        return quickselect(buffer.data(), 0, width - 1, width / 2);
    }

}; // RunningMedian

} // namespace detail

/**
 * Compute the centered running median, repeating the edge values to pad the
 * input.
 *
 * @param data Input array with `size` elements.
 * @param size Number of input elements.
 * @param width Odd median-window width, less than `size`.
 * @param out Output buffer with capacity for `size` elements.
 * @throws std::invalid_argument If `width` is even or is not less than `size`.
 */
inline void running_median(
    const float *__restrict__ data, size_t size, size_t width, float *__restrict__ out
) {
    if (!(width % 2))
        throw std::invalid_argument("width must be an odd number");

    if (!(width < size))
        throw std::invalid_argument("width must be < size");

    const size_t half = width / 2;
    auto rmed = detail::RunningMedian(width);

    // Initialize by pushing:
    // * 'half' copies of data[0]
    // * data[0]
    // * data[1:half]  i.e. 1 <= i < half
    for (size_t i = 0; i < half + 1; ++i)
        rmed.push(data[0]);

    for (size_t i = 1; i < half; ++i)
        rmed.push(data[i]);

    // From this point we can start pushing elements from data[half]
    // When we push data[i] we collect the running median with the window
    // centered on data[i - half]
    for (size_t i = half; i < size; ++i)
        out[i - half] = rmed.push(data[i]);

    // And now we deal with the last 'half' elements by pushing copies
    // of the last element: data[size - 1]
    for (size_t i = 0; i < half; ++i)
        out[size - half + i] = rmed.push(data[size - 1]);
}

} // namespace riptide

#endif // RUNNING_MEDIAN_HPP