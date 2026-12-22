#include "pfb/FFTWPlannerLock.h"

namespace pfb {

// Defined here, not inline in the header, so that there is exactly one mutex
// even when the library is a shared library used from several modules.
std::mutex &fftwPlannerMutex()
{
  static std::mutex mutex;
  return mutex;
}

} // namespace pfb
