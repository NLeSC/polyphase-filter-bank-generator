#ifndef PFB_FFTW_PLANNER_LOCK_H
#define PFB_FFTW_PLANNER_LOCK_H

// Internal to the library: not part of its interface.

#include <mutex>

namespace pfb {
namespace detail {

// FFTW's planner is not thread-safe: creating or destroying plans in several
// threads at the same time can crash. (Executing plans is thread-safe.) Every
// class in this library holds this lock while it creates or destroys a plan,
// so objects can be created in different threads. Code outside the library
// that uses FFTW at the same time should lock it as well.
inline std::mutex &fftwPlannerMutex()
{
  static std::mutex mutex;
  return mutex;
}

} // namespace detail
} // namespace pfb

#endif // PFB_FFTW_PLANNER_LOCK_H
