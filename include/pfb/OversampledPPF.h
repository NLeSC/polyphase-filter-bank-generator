#ifndef PFB_OVERSAMPLED_PPF_H
#define PFB_OVERSAMPLED_PPF_H

#include "FilterBank.h"
#include "Types.h"

#include <memory>
#include <span>
#include <vector>

namespace pfb {

namespace detail { class FFT; }

// A polyphase filter bank (analysis) that produces a new set of channels every
// `hop` input samples. With hop == nrChannels it is critically sampled and
// computes exactly what PPF does; with hop == nrChannels / 2 it is 2x
// oversampled, which is what makes (near-)perfect reconstruction with
// InversePPF possible.
//
// It uses the same prototype filter as PPF (FilterBank) and the same channel
// order: channel k is centred at frequency (k - nrChannels/2) / nrChannels
// cycles per sample.
//
// Frame t is computed from the input up to sample n0 = t * hop + hop - 1:
//   out[k][t] = sum_l h[l] x[n0 - l] (-1)^(n0 - l) exp(-2 pi i k (n0 - l) / nrChannels)
// where h is the prototype filter. The input before the first call is zero.
class OversampledPPF
{
  public:
    // Throws std::invalid_argument if nrChannels is not even and positive, if
    // hop is not between 1 and nrChannels, or if nrTaps or nrFramesPerCall is 0.
    OversampledPPF(unsigned nrChannels, unsigned nrTaps, unsigned hop, unsigned nrFramesPerCall,
                   WindowType windowType = WindowType::Kaiser);
    ~OversampledPPF();

    OversampledPPF(OversampledPPF &&) noexcept;
    OversampledPPF &operator=(OversampledPPF &&) noexcept;

    // in:  nrFramesPerCall * hop samples
    // out: nrChannels * nrFramesPerCall samples; out[channel * nrFramesPerCall + frame]
    // Throws std::invalid_argument if a size is wrong.
    void filter(std::span<const fcomplex> in, std::span<fcomplex> out);

    unsigned getNrChannels() const { return nrChannels; }
    unsigned getNrTaps() const { return nrTaps; }
    unsigned getHop() const { return hop; }
    unsigned getNrFramesPerCall() const { return nrFramesPerCall; }

  private:
    unsigned nrChannels, nrTaps, hop, nrFramesPerCall;
    std::vector<float> prototype;   // [nrChannels * nrTaps], natural order
    std::vector<fcomplex> history;  // the last nrChannels * nrTaps input samples, oldest first
    std::vector<fcomplex> folded;   // [nrChannels]
    unsigned long long nrSamplesSeen;
    std::unique_ptr<detail::FFT> fft;
};

} // namespace pfb

#endif // PFB_OVERSAMPLED_PPF_H
