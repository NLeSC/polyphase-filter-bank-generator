#ifndef INVERSE_PPF_H
#define INVERSE_PPF_H

#include "FIR.h"

#include <boost/multi_array.hpp>
#include <fftw3.h>
#include <complex>
#include <vector>

namespace pfb {

// The inverse of a polyphase filter bank (synthesis): turns channels produced
// by PPF (hop == nrChannels) or OversampledPPF back into one time series.
//
// For every frame it does an inverse FFT over the channels, multiplies by the
// synthesis filter and adds the result to the output (overlap-add); each frame
// completes `hop` output samples.
//
// The synthesis filter g depends on the hop:
// - hop == nrChannels (critically sampled): g is the prototype filter itself,
//   the usual inverse. Reconstruction is good only away from channel edges:
//   there the channels alias into each other, and no inverse can undo that.
// - hop <= nrChannels / 2 (oversampled): g is designed by least squares so
//   that the whole chain is a pure delay (the convolution of the prototype and
//   g is zero at every nrChannels-th sample except one), while g suppresses
//   the images that upsampling creates. The signal then comes back to about
//   -80 dB (g as long as the prototype) or -100 dB (twice as long).
//
// Output sample n equals input sample n - getDelay(), with gain 1.
class InversePPF
{
  public:
    // synthesisLength is the length of g; 0 means the prototype's length.
    // It is ignored when hop == nrChannels.
    InversePPF(unsigned nrChannels, unsigned nrTaps, unsigned hop, unsigned nrFramesPerCall,
               unsigned synthesisLength = 0);
    ~InversePPF();

    InversePPF(const InversePPF &) = delete;
    InversePPF &operator=(const InversePPF &) = delete;

    // in = [nrChannels][nrFramesPerCall], as produced by PPF or OversampledPPF
    // out = 1D array of nrFramesPerCall * hop samples
    void filter(const boost::multi_array<fcomplex, 2> &in, std::vector<fcomplex> &out);

    // Forget all input so far, as if newly constructed (keeps the synthesis filter).
    void reset();

    // The delay from analysis input to synthesis output, in samples.
    unsigned getDelay() const;

    const std::vector<double> &getSynthesisFilter() const;

  private:
    void designMatched(const std::vector<double> &h);
    void designLeastSquares(const std::vector<double> &h, unsigned length);

    const unsigned nrChannels, nrTaps, hop, nrFramesPerCall;
    std::vector<double> synthesis;                 // g
    unsigned delay;
    std::vector<std::complex<double> > overlapAdd; // [g.size()]: output not yet complete
    unsigned long long nrFramesSeen;

    fftwf_complex *fftIn, *fftOut;                 // from fftwf_malloc, [nrChannels] each
    fftwf_plan plan;
};

} // namespace pfb

#endif // INVERSE_PPF_H
