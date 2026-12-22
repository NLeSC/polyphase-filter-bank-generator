// Prints the impulse response of the FIR filter of channel 0 of a filter bank,
// one value per line, for plotting with gnuplot (make plot).

#include "pfb/FilterBank.h"
#include "pfb/FIR.h"

#include <cstdlib>
#include <iostream>

using namespace std;
using namespace pfb;


int main(int argc, char *argv[])
{
  unsigned channels = 4;
  unsigned taps = 256;
  WindowType window = WindowType::Kaiser;

  if (argc == 1) {
    ; // use default settings
  } else if (argc != 4) {
    cerr << "Usage: " << argv[0] << " [nrChannels] [nrTaps] [windowType]" << endl;
    cerr << "       where windowType is one of HAMMING, BLACKMAN, GAUSSIAN, KAISER" << endl;
    return EXIT_FAILURE;
  } else {
    channels = atoi(argv[1]);
    taps = atoi(argv[2]);

    auto type = windowTypeFromString(argv[3]);
    if (!type) {
      cerr << "WindowType should be one of HAMMING, BLACKMAN, GAUSSIAN, KAISER" << endl;
      return EXIT_FAILURE;
    }
    window = *type;
  }

  try {
    FilterBank fb(channels, taps, window);
    fb.reverseTaps();

    FIR fir(fb.getWeights(0));
    fir.processNextSample(fcomplex(1, 0));

    for (unsigned i = 1; i < taps; i++) {
      cout << fir.processNextSample(fcomplex(0, 0)).real() << endl;
    }
  } catch (const exception &e) {
    cerr << argv[0] << ": " << e.what() << endl;
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
