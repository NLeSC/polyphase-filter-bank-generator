// Demo: split a known signal into frequency channels with a polyphase filter
// bank (PPF), put it back together with the inverse PPF, and check that the
// original signal comes out again.
//
// The same signals go through two chains:
//   critically sampled: PPF (hop = channels)                 -> InversePPF
//   2x oversampled:     OversampledPPF (hop = channels / 2)  -> InversePPF
//
// Usage: reconstruction-demo [nrChannels nrTaps] [data file]
// With a data file, the reconstruction error for the chirp is written to it as a
// function of frequency, for plotting with gnuplot (make demo/reconstruction.pdf).

#include "PPF.h"
#include "OversampledPPF.h"
#include "InversePPF.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace std;
using namespace pfb;


struct Signal {
  string description;
  vector<fcomplex> samples;
};


// Runs the signal through analysis and synthesis, in blocks of nrFrames frames.
// The signal length must be a multiple of nrFrames * hop.
template <typename Analysis>
static vector<fcomplex> roundTrip(Analysis &analysis, InversePPF &synthesis, unsigned nrChannels,
                                  unsigned hop, unsigned nrFrames, const vector<fcomplex> &signal)
{
  boost::multi_array<fcomplex, 2> channels(boost::extents[nrChannels][nrFrames]);
  vector<fcomplex> in(nrFrames * hop), out(nrFrames * hop), result;

  for (size_t start = 0; start + in.size() <= signal.size(); start += in.size()) {
    copy(signal.begin() + start, signal.begin() + start + in.size(), in.begin());
    analysis.filter(in, channels);
    synthesis.filter(channels, out);
    result.insert(result.end(), out.begin(), out.end());
  }
  return result;
}


// Signal-to-error ratio in dB of output against the input delayed by `delay`
// samples, skipping the first `skip` output samples (while the filters fill up).
static double snr(const vector<fcomplex> &input, const vector<fcomplex> &output, unsigned delay, unsigned skip)
{
  double signal = 0.0, error = 0.0;
  for (size_t n = delay + skip; n < output.size(); n++) {
    complex<double> expected = input[n - delay], actual = output[n];
    signal += norm(expected);
    error += norm(actual - expected);
  }
  return 10.0 * log10(signal / error);
}


int main(int argc, char *argv[])
{
  unsigned nrChannels = 16, nrTaps = 16;
  const char *dataFile = NULL;

  if (argc == 2) {
    dataFile = argv[1];
  } else if (argc == 3 || argc == 4) {
    nrChannels = atoi(argv[1]);
    nrTaps = atoi(argv[2]);
    dataFile = argc == 4 ? argv[3] : NULL;
  } else if (argc != 1) {
    fprintf(stderr, "Usage: %s [nrChannels nrTaps] [data file]\n", argv[0]);
    return EXIT_FAILURE;
  }
  if (nrChannels < 2 || nrChannels % 2 != 0 || nrTaps < 1) {
    fprintf(stderr, "nrChannels must be even and at least 2, nrTaps at least 1\n");
    return EXIT_FAILURE;
  }

  const unsigned C = nrChannels, N = nrChannels * nrTaps, nrFrames = 64;
  const size_t length = (size_t) C * nrFrames * (8 + 8 * N / (C * nrFrames)); // a multiple of both block sizes

  // ------------------------------------------------------------ test signals
  // Frequencies in cycles per sample (-0.5 to 0.5). Channel k is centred at (k - C/2) / C.
  vector<Signal> signals;
  auto tone = [&](double f) {
    vector<fcomplex> s(length);
    for (size_t n = 0; n < length; n++) s[n] = polar(1.0f, (float) fmod(2.0 * std::numbers::pi * f * n, 2.0 * std::numbers::pi));
    return s;
  };

  char text[100];
  snprintf(text, sizeof text, "tone at a channel centre (%.4f)", 3.0 / C);
  signals.push_back({ text, tone(3.0 / C) });
  snprintf(text, sizeof text, "tone at a channel edge (%.4f)", 3.5 / C);
  signals.push_back({ text, tone(3.5 / C) });

  vector<fcomplex> chirp(length); // sweeps the whole band, -0.5 to 0.5
  for (size_t n = 0; n < length; n++) {
    double phase = std::numbers::pi * ((double) n * n / length - (double) n);
    chirp[n] = polar(1.0f, (float) fmod(phase, 2.0 * std::numbers::pi));
  }
  signals.push_back({ "chirp across the whole band", chirp });

  vector<fcomplex> noise(length);
  srand(1);
  for (fcomplex &x : noise) x = fcomplex(rand() / (float) RAND_MAX - 0.5f, rand() / (float) RAND_MAX - 0.5f);
  signals.push_back({ "white noise", noise });

  // -------------------------------------------------------------- round trips
  printf("Polyphase filter bank round trip: %u channels, %u taps (prototype filter of %u coefficients)\n\n", C, nrTaps, N);
  printf("Reconstruction quality: signal-to-error ratio in dB, output against the delayed input,\n");
  printf("without any fitted gain (higher is better; ~100 dB is the limit of the filters and float).\n\n");
  printf("%-38s %20s %20s\n", "signal", "critically sampled", "2x oversampled");

  // Designing the oversampled synthesis filter takes a while for large filter
  // banks, so do it once and reset the synthesis between signals.
  InversePPF inverseCritical(C, nrTaps, C, nrFrames);
  InversePPF inverseOversampled(C, nrTaps, C / 2, nrFrames);
  const unsigned delayCritical = inverseCritical.getDelay(), delayOversampled = inverseOversampled.getDelay();
  vector<fcomplex> chirpCritical, chirpOversampled;

  for (size_t i = 0; i < signals.size(); i++) {
    const Signal &signal = signals[i];

    PPF ppf(C, nrTaps, nrFrames, false);
    inverseCritical.reset();
    vector<fcomplex> critical = roundTrip(ppf, inverseCritical, C, C, nrFrames, signal.samples);

    OversampledPPF oversampledPPF(C, nrTaps, C / 2, nrFrames);
    inverseOversampled.reset();
    vector<fcomplex> oversampled = roundTrip(oversampledPPF, inverseOversampled, C, C / 2, nrFrames, signal.samples);

    printf("%-38s %17.1f dB %17.1f dB\n", signal.description.c_str(),
           snr(signal.samples, critical, delayCritical, 2 * N),
           snr(signal.samples, oversampled, delayOversampled, 2 * N));

    if (i == 2) { // the chirp
      chirpCritical = critical;
      chirpOversampled = oversampled;
    }
  }

  printf("\nDelay from input to output: %u samples (critically sampled), %u samples (oversampled).\n",
         delayCritical, delayOversampled);
  printf("\nThe critically sampled bank reconstructs only signals away from channel edges: there,\n"
         "neighbouring channels alias into each other when every channel keeps only 1 of %u samples,\n"
         "and no inverse can undo that. The 2x oversampled bank leaves room for the filter edges,\n"
         "so its inverse gets the original signal back for any frequency.\n", C);

  // ------------------------------------------------------------ data for plotting
  if (dataFile != NULL) {
    FILE *f = fopen(dataFile, "w");
    if (f == NULL) {
      perror(dataFile);
      return EXIT_FAILURE;
    }
    // The chirp's frequency at input sample n is n / length - 0.5 cycles per sample.
    // The error is |output - input| in dB (the chirp has amplitude 1, so 0 dB).
    fprintf(f, "# frequency  error_critically_sampled_dB  error_oversampled_dB\n");
    auto dB = [](double v) { return 20.0 * log10(max(v, 1e-9)); };
    for (size_t n = 2 * N; n + delayCritical < chirpCritical.size() && n + delayOversampled < chirpOversampled.size(); n++) {
      fprintf(f, "%.6f %.2f %.2f\n", (double) n / length - 0.5,
              dB(abs(chirpCritical[n + delayCritical] - chirp[n])),
              dB(abs(chirpOversampled[n + delayOversampled] - chirp[n])));
    }
    fclose(f);
    printf("\nWrote the chirp and its reconstructions to %s.\n", dataFile);
  }

  return EXIT_SUCCESS;
}
