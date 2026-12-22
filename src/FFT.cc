#include "FFT.h"
#include "pfb/FFTWPlannerLock.h"

#include <mutex>
#include <new>
#include <stdexcept>

namespace pfb {
namespace detail {

FFT::FFT(unsigned size, Direction direction)
:
  in(static_cast<fftwf_complex *>(fftwf_malloc(size * sizeof(fftwf_complex)))),
  out(static_cast<fftwf_complex *>(fftwf_malloc(size * sizeof(fftwf_complex)))),
  plan(nullptr)
{
  if (in == nullptr || out == nullptr) {
    fftwf_free(in);
    fftwf_free(out);
    throw std::bad_alloc();
  }

  {
    std::lock_guard<std::mutex> lock(pfb::fftwPlannerMutex());
    plan = fftwf_plan_dft_1d(size, in, out, direction, FFTW_ESTIMATE);
  }

  if (plan == nullptr) {
    fftwf_free(in);
    fftwf_free(out);
    throw std::runtime_error("cannot create an FFTW plan");
  }
}


FFT::~FFT()
{
  {
    std::lock_guard<std::mutex> lock(pfb::fftwPlannerMutex());
    fftwf_destroy_plan(plan);
  }
  fftwf_free(in);
  fftwf_free(out);
}

} // namespace detail
} // namespace pfb
