#include "pfb/OversampledPPF.h"
#include "FFT.h"

#include <algorithm>
#include <stdexcept>

namespace pfb {

OversampledPPF::OversampledPPF(unsigned nrChannels, unsigned nrTaps, unsigned hop, unsigned nrFramesPerCall,
                               WindowType windowType)
:
  nrChannels(nrChannels),
  nrTaps(nrTaps),
  hop(hop),
  nrFramesPerCall(nrFramesPerCall),
  nrSamplesSeen(0)
{
  if (nrChannels == 0 || nrChannels % 2 != 0) {
    throw std::invalid_argument("OversampledPPF: nrChannels must be even");
  }
  if (hop == 0 || hop > nrChannels) {
    throw std::invalid_argument("OversampledPPF: hop must be between 1 and nrChannels");
  }
  if (nrFramesPerCall == 0) {
    throw std::invalid_argument("OversampledPPF: nrFramesPerCall must be at least 1");
  }

  prototype = FilterBank(nrChannels, nrTaps, windowType).getPrototypeFilter();
  history.resize(prototype.size());
  folded.resize(nrChannels);
  fft = std::make_unique<detail::FFT>(nrChannels, detail::FFT::Forward);
}


OversampledPPF::~OversampledPPF() = default;
OversampledPPF::OversampledPPF(OversampledPPF &&) noexcept = default;
OversampledPPF &OversampledPPF::operator=(OversampledPPF &&) noexcept = default;


void OversampledPPF::filter(std::span<const fcomplex> in, std::span<fcomplex> out)
{
  if (in.size() != (size_t) nrFramesPerCall * hop) {
    throw std::invalid_argument("OversampledPPF::filter: input must have nrFramesPerCall * hop samples");
  }
  if (out.size() != (size_t) nrChannels * nrFramesPerCall) {
    throw std::invalid_argument("OversampledPPF::filter: output must have nrChannels * nrFramesPerCall samples");
  }

  const unsigned N = nrChannels * nrTaps, period = 2 * nrChannels;
  fcomplex *fftIn = fft->input();
  const fcomplex *fftOut = fft->output();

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

    std::copy(folded.begin(), folded.end(), fftIn);
    fft->execute();

    for (unsigned chan = 0; chan < nrChannels; chan++) {
      out[chan * nrFramesPerCall + frame] = fftOut[chan];
    }
  }
}

} // namespace pfb
