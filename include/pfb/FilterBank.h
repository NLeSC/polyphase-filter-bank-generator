#ifndef PFB_FILTER_BANK_H
#define PFB_FILTER_BANK_H

#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace pfb {

// The window that shapes the prototype filter.
enum class WindowType { Hamming, Blackman, Gaussian, Kaiser };

// "Hamming", "Blackman", "Gaussian" or "Kaiser".
const char *toString(WindowType windowType);

// The inverse of toString, ignoring case: "kaiser" and "KAISER" also give
// WindowType::Kaiser. Returns no value for an unknown name.
std::optional<WindowType> windowTypeFromString(std::string_view name);


// The prototype low-pass filter of a polyphase filter bank, split over its
// channels. The filter has nrChannels * nrTaps coefficients h[n], with its
// cut-off at 1 / nrChannels of the Nyquist frequency, designed like Octave's
// fir2(n, [0 w w 1], [1 1 0 0], grid_n, 0, window).
//
// Coefficient h[tap * nrChannels + channel] belongs to the FIR filter of that
// channel: getWeights(channel)[tap].
class FilterBank
{
  public:
    // Throws std::invalid_argument if nrChannels or nrTaps is 0, or if
    // windowType is not one of the enumerators.
    FilterBank(unsigned nrChannels, unsigned nrTaps, WindowType windowType = WindowType::Kaiser);

    unsigned getNrChannels() const;
    unsigned getNrTaps() const;
    WindowType getWindowType() const;

    // The nrTaps weights of one channel.
    std::span<float> getWeights(unsigned channel);
    std::span<const float> getWeights(unsigned channel) const;

    // All weights, [nrChannels][nrTaps].
    std::span<float> getWeights();
    std::span<const float> getWeights() const;

    // The whole filter in its natural order: h[tap * nrChannels + channel].
    // It includes the effect of reverseTaps and negateWeights, if called.
    std::vector<float> getPrototypeFilter() const;

    // Reverse the order of the taps of each channel. FIR implementations that
    // run over the taps backwards need this; PPF does.
    void reverseTaps();

    // Negate the weights of all odd channels. In a PPF this multiplies every
    // second FFT input by -1, which shifts the output by nrChannels / 2
    // channels: channel k is then centred at (k - nrChannels / 2) / nrChannels
    // cycles per sample, so the channels come out in order of frequency.
    // LOFAR does this.
    void negateWeights();

  private:
    unsigned nrChannels;
    unsigned nrTaps;
    WindowType windowType;

    std::vector<float> weights; // [nrChannels][nrTaps]
};

} // namespace pfb

#endif // PFB_FILTER_BANK_H
