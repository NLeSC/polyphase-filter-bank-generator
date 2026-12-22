#ifndef PFB_FFTW_PLANNER_LOCK_H
#define PFB_FFTW_PLANNER_LOCK_H

#include <mutex>

namespace pfb {

// FFTW's planner is not thread-safe: creating or destroying plans in several
// threads at the same time can crash. (Executing plans is thread-safe.) Every
// class in this library holds this lock while it creates or destroys a plan,
// so objects can be created in different threads. Code outside the library
// that creates or destroys FFTW plans while the library may be doing so
// should lock it as well:
//
//   std::lock_guard<std::mutex> lock(pfb::fftwPlannerMutex());
std::mutex &fftwPlannerMutex();

} // namespace pfb

#endif // PFB_FFTW_PLANNER_LOCK_H
