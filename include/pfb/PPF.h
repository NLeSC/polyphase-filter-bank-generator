#ifndef PFB_PPF_H
#define PFB_PPF_H

#include "FilterBank.h"
#include "FIR.h"
#include "Types.h"

#include <memory>
#include <span>
#include <vector>

namespace pfb {

namespace detail { class FFT; }

// A critically sampled polyphase filter bank (analysis): it splits a stream of
// complex samples into nrChannels channels, producing one sample per channel
// for every nrChannels input samples (a frame).
//
// Channel k is centred at (k - nrChannels / 2) / nrChannels cycles per sample.
// Consecutive calls of filter() continue the same stream; the input before the
// first call is zero.
class PPF
{
  public:
    // Throws std::invalid_argument if nrChannels, nrTaps or nrFramesPerCall is 0.
    PPF(unsigned nrChannels, unsigned nrTaps, unsigned nrFramesPerCall,
        WindowType windowType = WindowType::Kaiser);
    ~PPF();

    PPF(PPF &&) noexcept;
    PPF &operator=(PPF &&) noexcept;

    // in:  nrFramesPerCall * nrChannels samples
    // out: nrChannels * nrFramesPerCall samples; out[channel * nrFramesPerCall + frame]
    // Throws std::invalid_argument if a size is wrong.
    void filter(std::span<const fcomplex> in, std::span<fcomplex> out);

    unsigned getNrChannels() const { return nrChannels; }
    unsigned getNrTaps() const { return nrTaps; }
    unsigned getNrFramesPerCall() const { return nrFramesPerCall; }

  private:
    unsigned nrChannels, nrTaps, nrFramesPerCall;
    std::vector<FIR> FIRs; // [nrChannels]
    std::unique_ptr<detail::FFT> fft;
};

} // namespace pfb

#endif // PFB_PPF_H
