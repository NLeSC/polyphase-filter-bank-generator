#include "OversampledPPF.h"
#include "FFTWPlannerLock.h"

#include <algorithm>
#include <mutex>
#include <new>
#include <stdexcept>

namespace pfb {


std::vector<float> prototypeFilter(const FilterBank &filterBank)
{
  unsigned C = filterBank.getNrChannels(), T = filterBank.getNrTaps();
  const float *weights = filterBank.getWeights();
  std::vector<float> h(C * T);

  for (unsigned tap = 0; tap < T; tap++) {
    for (unsigned chan = 0; chan < C; chan++) {
      h[tap * C + chan] = weights[chan * T + tap];
    }
  }
  return h;
}


OversampledPPF::OversampledPPF(unsigned nrChannels, unsigned nrTaps, unsigned hop, unsigned nrFramesPerCall)
:
  nrChannels(nrChannels),
  nrTaps(nrTaps),
  hop(hop),
  nrFramesPerCall(nrFramesPerCall),
  history(nrChannels * nrTaps),
  nrSamplesSeen(0),
  fftIn(NULL),
  fftOut(NULL),
  plan(NULL)
{
  if (nrChannels == 0 || nrChannels % 2 != 0) {
    throw std::invalid_argument("OversampledPPF: nrChannels must be even");
  }
  if (hop == 0 || hop > nrChannels) {
    throw std::invalid_argument("OversampledPPF: hop must be between 1 and nrChannels");
  }

  FilterBank filterBank(false, nrChannels, nrTaps, KAISER);
  prototype = prototypeFilter(filterBank);

  fftIn  = static_cast<fftwf_complex *>(fftwf_malloc(nrChannels * sizeof(fftwf_complex)));
  fftOut = static_cast<fftwf_complex *>(fftwf_malloc(nrChannels * sizeof(fftwf_complex)));
  if (fftIn == NULL || fftOut == NULL) {
    fftwf_free(fftIn);
    fftwf_free(fftOut);
    throw std::bad_alloc();
  }

  {
    std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
    plan = fftwf_plan_dft_1d(nrChannels, fftIn, fftOut, FFTW_FORWARD, FFTW_ESTIMATE);
  }
  if (plan == NULL) {
    fftwf_free(fftIn);
    fftwf_free(fftOut);
    throw std::runtime_error("OversampledPPF: cannot create FFTW plan");
  }
}


OversampledPPF::~OversampledPPF()
{
  {
    std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
    fftwf_destroy_plan(plan);
  }
  fftwf_free(fftIn);
  fftwf_free(fftOut);
}


void OversampledPPF::filter(const std::vector<fcomplex> &in, boost::multi_array<fcomplex, 2> &out)
{
  if (in.size() != (size_t) nrFramesPerCall * hop) {
    throw std::invalid_argument("OversampledPPF::filter: input must have nrFramesPerCall * hop samples");
  }
  if (out.shape()[0] != nrChannels || out.shape()[1] != nrFramesPerCall) {
    throw std::invalid_argument("OversampledPPF::filter: output must be [nrChannels][nrFramesPerCall]");
  }

  const unsigned N = nrChannels * nrTaps, period = 2 * nrChannels;
  std::vector<fcomplex> folded(nrChannels);
  fcomplex *fftInData  = reinterpret_cast<fcomplex *>(fftIn);
  fcomplex *fftOutData = reinterpret_cast<fcomplex *>(fftOut);

  for (unsigned frame = 0; frame < nrFramesPerCall; frame++) {
    // Shift `hop` new samples into the history.
    std::move(history.begin() + hop, history.end(), history.begin());
    std::copy(in.begin() + frame * hop, in.begin() + (frame + 1) * hop, history.end() - hop);
    nrSamplesSeen += hop;

    // Weight the last N samples with the prototype filter and fold them onto
    // nrChannels bins by sample index modulo nrChannels. The factor (-1)^n
    // shifts the output by nrChannels / 2 channels, like PPF's negateWeights.
    std::fill(folded.begin(), folded.end(), fcomplex(0, 0));
    unsigned idx = (nrSamplesSeen - 1) % period; // index of the newest sample, modulo 2 * nrChannels

    for (unsigned l = 0; l < N; l++) {
      fcomplex v = prototype[l] * history[N - 1 - l];
      folded[idx % nrChannels] += idx % 2 == 0 ? v : -v;
      idx = idx == 0 ? period - 1 : idx - 1;
    }

    std::copy(folded.begin(), folded.end(), fftInData);
    fftwf_execute(plan);

    for (unsigned chan = 0; chan < nrChannels; chan++) {
      out[chan][frame] = fftOutData[chan];
    }
  }
}

} // namespace pfb
