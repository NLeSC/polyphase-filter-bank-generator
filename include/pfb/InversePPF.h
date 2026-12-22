#ifndef PFB_INVERSE_PPF_H
#define PFB_INVERSE_PPF_H

#include "FilterBank.h"
#include "Types.h"

#include <complex>
#include <memory>
#include <span>
#include <vector>

namespace pfb {

namespace detail { class FFT; }

// The inverse of a polyphase filter bank (synthesis): turns channels produced
// by PPF (hop == nrChannels) or OversampledPPF back into one time series.
// Use the same nrChannels, nrTaps, hop and windowType as for the analysis.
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
    // Throws std::invalid_argument if nrChannels is not even and positive, if
    // hop is neither nrChannels nor a divisor of nrChannels of at most
    // nrChannels / 2, or if nrTaps or nrFramesPerCall is 0.
    InversePPF(unsigned nrChannels, unsigned nrTaps, unsigned hop, unsigned nrFramesPerCall,
               WindowType windowType = WindowType::Kaiser, unsigned synthesisLength = 0);
    ~InversePPF();

    InversePPF(InversePPF &&) noexcept;
    InversePPF &operator=(InversePPF &&) noexcept;

    // in:  nrChannels * nrFramesPerCall samples; in[channel * nrFramesPerCall + frame],
    //      as produced by PPF or OversampledPPF
    // out: nrFramesPerCall * hop samples
    // Throws std::invalid_argument if a size is wrong.
    void filter(std::span<const fcomplex> in, std::span<fcomplex> out);

    // Forget all input so far, as if newly constructed (keeps the synthesis filter).
    void reset();

    // The delay from analysis input to synthesis output, in samples.
    unsigned getDelay() const;

    const std::vector<double> &getSynthesisFilter() const;

    unsigned getNrChannels() const { return nrChannels; }
    unsigned getNrTaps() const { return nrTaps; }
    unsigned getHop() const { return hop; }
    unsigned getNrFramesPerCall() const { return nrFramesPerCall; }

  private:
    void designMatched(const std::vector<double> &h);
    void designLeastSquares(const std::vector<double> &h, unsigned length);

    unsigned nrChannels, nrTaps, hop, nrFramesPerCall;
    std::vector<double> synthesis;                 // g
    unsigned delay;
    std::vector<std::complex<double> > overlapAdd; // [g.size()]: output not yet complete
    unsigned long long nrFramesSeen;
    std::unique_ptr<detail::FFT> fft;
};

} // namespace pfb

#endif // PFB_INVERSE_PPF_H
