#ifndef OVERSAMPLED_PPF_H
#define OVERSAMPLED_PPF_H

#include "FilterBank.h"
#include "FIR.h"

#include <boost/multi_array.hpp>
#include <fftw3.h>
#include <vector>

namespace pfb {

// A polyphase filter bank (analysis) that produces a new set of channels every
// `hop` input samples. With hop == nrChannels it is critically sampled and
// computes exactly what PPF does; with hop == nrChannels / 2 it is 2x
// oversampled, which is what makes (near-)perfect reconstruction with
// InversePPF possible.
//
// It uses the same prototype filter as PPF (FilterBank, Kaiser window) and the
// same channel order: channel k is centred at frequency (k - nrChannels/2) /
// nrChannels cycles per sample.
//
// Frame t is computed from the input up to sample n0 = t * hop + hop - 1:
//   out[k][t] = sum_l h[l] x[n0 - l] (-1)^(n0 - l) exp(-2 pi i k (n0 - l) / nrChannels)
// where h is the prototype filter. The input before the first call is zero.
class OversampledPPF
{
  public:
    OversampledPPF(unsigned nrChannels, unsigned nrTaps, unsigned hop, unsigned nrFramesPerCall);
    ~OversampledPPF();

    OversampledPPF(const OversampledPPF &) = delete;
    OversampledPPF &operator=(const OversampledPPF &) = delete;

    // in = 1D array of nrFramesPerCall * hop samples
    // out = [nrChannels][nrFramesPerCall]
    void filter(const std::vector<fcomplex> &in, boost::multi_array<fcomplex, 2> &out);

  private:
    const unsigned nrChannels, nrTaps, hop, nrFramesPerCall;
    std::vector<float> prototype;   // [nrChannels * nrTaps], natural order
    std::vector<fcomplex> history;  // the last nrChannels * nrTaps input samples, oldest first
    unsigned long long nrSamplesSeen;

    fftwf_complex *fftIn, *fftOut;  // from fftwf_malloc, [nrChannels] each
    fftwf_plan plan;
};

// The prototype filter of a FilterBank in natural order: h[tap * channels + channel].
std::vector<float> prototypeFilter(const FilterBank &filterBank);

} // namespace pfb

#endif // OVERSAMPLED_PPF_H
