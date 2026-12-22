#include "pfb/PPF.h"
#include "FFT.h"

#include <stdexcept>

namespace pfb {

PPF::PPF(unsigned nrChannels, unsigned nrTaps, unsigned nrFramesPerCall, WindowType windowType)
:
  nrChannels(nrChannels),
  nrTaps(nrTaps),
  nrFramesPerCall(nrFramesPerCall)
{
  if (nrFramesPerCall == 0) {
    throw std::invalid_argument("PPF: nrFramesPerCall must be at least 1");
  }

  FilterBank filterBank(nrChannels, nrTaps, windowType);

  // The commutator in filter() gives channel chan the samples time * nrChannels + chan.
  // With that ordering, each FIR filter needs its taps in reverse order.
  filterBank.reverseTaps();

  // Multiply every second FFT input by -1, so the channels come out in order
  // of frequency (see FilterBank::negateWeights).
  filterBank.negateWeights();

  FIRs.reserve(nrChannels);
  for (unsigned chan = 0; chan < nrChannels; chan ++) {
    FIRs.emplace_back(filterBank.getWeights(chan));
  }

  fft = std::make_unique<detail::FFT>(nrChannels, detail::FFT::Forward);
}


PPF::~PPF() = default;
PPF::PPF(PPF &&) noexcept = default;
PPF &PPF::operator=(PPF &&) noexcept = default;


void PPF::filter(std::span<const fcomplex> in, std::span<fcomplex> out)
{
  if (in.size() != (size_t) nrFramesPerCall * nrChannels) {
    throw std::invalid_argument("PPF::filter: input must have nrFramesPerCall * nrChannels samples");
  }
  if (out.size() != (size_t) nrChannels * nrFramesPerCall) {
    throw std::invalid_argument("PPF::filter: output must have nrChannels * nrFramesPerCall samples");
  }

  // The input is one time series. A commutator hands out the samples in turn:
  // sample time * nrChannels + chan goes to the FIR filter of channel chan.
  // The FIR filters keep their own history, so consecutive calls continue the
  // same stream.
  fcomplex *fftIn = fft->input();
  const fcomplex *fftOut = fft->output();

  for (unsigned time = 0; time < nrFramesPerCall; time ++) {
    for (unsigned chan = 0; chan < nrChannels; chan ++) {
      fftIn[chan] = FIRs[chan].processNextSample(in[time * nrChannels + chan]);
    }

    fft->execute();

    for (unsigned chan = 0; chan < nrChannels; chan ++) {
      out[chan * nrFramesPerCall + time] = fftOut[chan];
    }
  }
}

} // namespace pfb
