#ifndef PFB_FFT_H
#define PFB_FFT_H

// Internal to the library: not part of its interface.

#include "pfb/Types.h"

#include <fftw3.h>

namespace pfb {
namespace detail {

// A single-precision complex FFT of a fixed size. It owns its input and output
// buffers: they come from fftwf_malloc, so they are aligned for FFTW's SIMD
// code, and the plan always runs on these same buffers. Plan creation and
// destruction hold fftwPlannerMutex(), so FFTs can be made in any thread.
class FFT
{
  public:
    enum Direction { Forward = FFTW_FORWARD, Backward = FFTW_BACKWARD };

    // Throws std::bad_alloc or std::runtime_error.
    FFT(unsigned size, Direction direction);
    ~FFT();

    FFT(const FFT &) = delete;
    FFT &operator=(const FFT &) = delete;

    fcomplex *input()  { return reinterpret_cast<fcomplex *>(in); }
    fcomplex *output() { return reinterpret_cast<fcomplex *>(out); }

    // output[k] = sum_n input[n] exp(-+2 pi i k n / size): - for Forward, + for Backward.
    void execute() { fftwf_execute(plan); }

  private:
    fftwf_complex *in, *out;
    fftwf_plan plan;
};

} // namespace detail
} // namespace pfb

#endif // PFB_FFT_H
