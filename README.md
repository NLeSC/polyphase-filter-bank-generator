# POLYPHASE FILTER BANK GENERATOR

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25606699.svg)](https://doi.org/10.5281/zenodo.25606699)

Implemented by Rob V. van Nieuwpoort, http://www.vannieuwpoort.com/, at the Netherlands eScience center (https://www.esciencecenter.nl/) and currently Leiden University (https://liacs.leidenuniv.nl/).

This program is a stand-alone version of the polyphase filter bank generator I designed and implemented for the LOFAR telescope (http://www.lofar.org/). This code generates the filter weights for polyphase filter banks with arbitrary numbers of channels, and with configurable windows.  Window types currently supported are: HAMMING, BLACKMAN, GAUSSIAN, and KAISER.  The original code is a part of the LOFAR real-time central processor (the correlator). The code is completely generic, and can be used for other telescopes, or even completely different signal processing applications as well.

The paper below describes the LOFAR real-time central processing pipeline. This production pipeline uses the filter bank generator to generate the correct polyphase filter banks at run time, depending on the telescope parameters.

John W. Romein, P. Chris Broekema, Jan David Mol, Rob V. van Nieuwpoort:\
The LOFAR Correlator: Implementation and Performance Analysis,\
ACM Symposium on Principles and Practice of Parallel Programming (PPoPP’10), Bangalore, India, pp. 169-178, January, 2010.\
https://vannieuwpoort.com/wp-content/uploads/lofar.pdf

The paper describes the usage of the filter bank as follows.

The LOFAR subband data are processed by a Poly-Phase Filter bank (PPF) that splits a frequency subband into a number of narrower frequency channels. In this step, we trade time resolution for frequency resolution: we split a subband into N separate channels, but with an N-times lower sampling rate per channel. With the higher frequency resolution, we can remove RFI artifacts with a higher accuracy later in the pipeline. For LOFAR, typically a 195 KHz subband is split into 256 channels of 763 Hz, but the filter supports any reasonable power-of-two number of channels for different observation modes. The PPF consists of two parts. First, the data are filtered using Finite Impulse Response (FIR) filters. A FIR filter simply multiplies a sample with a real weight factor, and also adds a number of weighted samples from the past. Since we have to support different numbers of channels, our software automatically designs a filter bank with the desired properties and number of channels at run time, generating the FIR filter weights on the fly. This again demonstrates the flexibility of a software solution. For performance reasons, the implementation of the filter is done in assembly. Next, the filtered data are Fourier Transformed.

Please cite this paper if this code is useful to you (see [Citing this work](#citing-this-work)).


## Dependencies

This code needs a C++20 compiler (for example GCC 10 or newer) and FFTW3. (On Debian / Ubuntu based systems, you can use `sudo apt install libfftw3-dev` to install FFTW3.) CMake 3.21 or newer is needed to build and install the library; for a quick build in this directory, make is enough. Gnuplot is used to show the output, but this is optional. The output can also be shown with the web demo (see below).

## Compiling the code

The code is a library, called pfb. The public headers are in `include/pfb`, sources in `src`.

With CMake, to build the library, the tests and the demos, run the tests, and install:

```sh
cmake -S . -B build
cmake --build build
ctest --test-dir build
cmake --install build --prefix /usr/local
```

Add `-DBUILD_SHARED_LIBS=ON` for a shared library instead of a static one. The options `PFB_BUILD_TESTS`, `PFB_BUILD_DEMOS`, `PFB_BUILD_WEB_DEMO` (off by default) and `PFB_INSTALL` turn the parts on and off.

For a quick build in this directory, just type `make`. This builds `src/libpfb.a` and the demo programs in the demo directory, including one called `polyphase-filter-bank-generator`. You can run it as follows: `./demo/polyphase-filter-bank-generator [nrChannels] [nrTaps] [windowType]`, where windowType is one of HAMMING, BLACKMAN, GAUSSIAN, KAISER.

## Using the code in your own program

The library has these classes, each in its own header in `include/pfb` (`pfb/pfb.h` includes them all):

- `FilterBank` designs the filter weights (`pfb/FilterBank.h`),
- `FIR` is a single FIR filter (`pfb/FIR.h`),
- `PPF` is a critically sampled polyphase filter bank (`pfb/PPF.h`),
- `OversampledPPF` is a filter bank with a configurable hop, for example 2x oversampled (`pfb/OversampledPPF.h`),
- `InversePPF` turns the channels back into one time series (`pfb/InversePPF.h`).

In a CMake project, after installing pfb (add its prefix to `CMAKE_PREFIX_PATH` if it isn't a system directory):

```cmake
find_package(pfb 1.0 REQUIRED)
target_link_libraries(myprogram PRIVATE pfb::pfb)
```

You can also include this repository in your project with `add_subdirectory` or `FetchContent`; then only the library is built. Without CMake, use pkg-config: `pkg-config --cflags --libs pfb` (add `--static` for the static library).

For example, to split a signal into 256 channels with 16 taps per channel, 64 frames at a time:

```cpp
#include <pfb/PPF.h>

pfb::PPF ppf(256, 16, 64, pfb::WindowType::Kaiser); // nrChannels, nrTaps, nrFramesPerCall, window
std::vector<pfb::fcomplex> in(64 * 256), out(256 * 64);
ppf.filter(in, out); // out[channel * 64 + frame]; call again for the next 64 frames
```

All constructors take nrChannels and nrTaps first, then (for `OversampledPPF` and `InversePPF`) the hop, then nrFramesPerCall and the window type, which defaults to Kaiser. `filter()` takes any contiguous buffers (`std::span`), and checks their sizes. The public headers include only the standard library, not FFTW.

Everything is in the namespace `pfb`. Invalid arguments and failures are reported by throwing exceptions (`std::invalid_argument`, `std::bad_alloc`, `std::runtime_error`); the library prints nothing. The filter classes can be moved but not copied. Objects can be created and used in different threads; if your own code creates FFTW plans while the library may be doing so, lock `pfb::fftwPlannerMutex()` from `pfb/FFTWPlannerLock.h`, because FFTW's planner is not thread-safe.

Only a new major version (1.x to 2.0) may break the interface; minor versions (1.0 to 1.1) may add to it, and patch versions (1.0.0 to 1.0.1) only fix things. The version is in `pfb/version.h` (`PFB_VERSION_STRING`).

## Running the tests

Type `make test` (or run `ctest` in the CMake build directory). This builds and runs `tests/run_tests`, which checks:

- the filter for each window type against Octave's fir2 (reference data in `tests/data`),
- the frequency response of each window type: passband, -6 dB point at the channel edge, and stopband attenuation,
- the FIR filter and the polyphase filter bank (PPF): the output equals FIR filters followed by a DFT, consecutive blocks continue the same stream, and a test tone lands in the right channel,
- the oversampled filter bank and the inverse filter bank: the signal comes back after a round trip.

The tests need no extra tools. To regenerate the reference data, run `octave --no-gui -q tests/gen_fir2_reference.m`; this needs the Octave signal package.

## Visualizing the output

You can show the filter constants of the filter bank by running `make plot`. This will generate a small filter bank with 32 channels, and 16 filter taps per channel, using all different window options. The filter constants are saved to a file called `demo/[WINDOW]-example.data`. Next, gnuplot is used to plot the data, saving the result to `demo/example.pdf`.

![Filter constants for the four window types](demo/example.jpg)

## Reconstruction demo: splitting a signal into channels and back

Type `make demo`. This sends known signals (a tone at a channel centre, a tone at a channel edge, a chirp across the whole band, and white noise) through a polyphase filter bank and then through the inverse filter bank (`InversePPF`), and reports how exactly the original signal comes out again. You can also run it as `./demo/reconstruction-demo [nrChannels nrTaps]`. The demo lives in the demo directory; the filter banks it uses (`OversampledPPF`, `InversePPF`) are part of the library, for use in your own code.

It does this twice, with the same generated filter:

- critically sampled (`PPF`, a new set of channels every nrChannels samples): only signals away from the channel edges come back. At the edges, neighbouring channels alias into each other, and no inverse can undo that. Broadband signals come back with only about 10-13 dB signal-to-error ratio.
- 2x oversampled (`OversampledPPF`, a new set of channels every nrChannels / 2 samples): every signal comes back, with about 90-110 dB signal-to-error ratio, at gain 1 and a known delay. The synthesis filter is designed by least squares so that the round trip is a pure delay.

`make demo/reconstruction.pdf` plots the reconstruction error for the chirp against frequency (needs gnuplot).

## Web demo: explore the filter in a browser

Type `make web-demo` and open http://localhost:8080/ in a browser. Everything on the page updates while you change the number of channels, the number of taps and the window. The first tab, "Polyphase filter", shows:

- the frequency response of the prototype filter (drag over the plot to zoom in),
- the coefficients of the filter, and
- how much of a signal with a single frequency ends up in each channel, compared to a plain FFT (drag the signal to change its frequency).

The second tab, "Inverse Polyphase filter", shows how well the signal comes back when the channels are combined again, critically sampled and 2x oversampled (for up to 1,024 coefficients).

The library computes everything, in a small local web server that only listens on your own machine. For another port, run `./web/pfb-web-demo [port]`.

The polyphase filter:

![The web demo: the frequency response of the filter](web/screenshot-filter.png)

The inverse polyphase filter, with a signal at a channel edge, where critical sampling does not bring it back correctly:

![The web demo: the error of the combined signal, and the signal itself](web/screenshot-inverse.png)

The server uses [cpp-httplib](https://github.com/yhirose/cpp-httplib) (MIT license), which is included in `third_party/httplib`.


## Citing this work

If this code is useful to you, please cite the paper that describes the LOFAR correlator, which this filter bank generator was designed and implemented for:

John W. Romein, P. Chris Broekema, Jan David Mol, Rob V. van Nieuwpoort:\
The LOFAR Correlator: Implementation and Performance Analysis,\
ACM Symposium on Principles and Practice of Parallel Programming (PPoPP’10), Bangalore, India, pp. 169-178, January, 2010.\
DOI: [10.1145/1693453.1693477](https://doi.org/10.1145/1693453.1693477)

In BibTeX:

```bibtex
@inproceedings{romein2010lofar,
  author    = {Romein, John W. and Broekema, P. Chris and Mol, Jan David and van Nieuwpoort, Rob V.},
  title     = {The {LOFAR} Correlator: Implementation and Performance Analysis},
  booktitle = {Proceedings of the 15th ACM SIGPLAN Symposium on Principles and Practice of Parallel Programming (PPoPP'10)},
  pages     = {169--178},
  address   = {Bangalore, India},
  month     = jan,
  year      = {2010},
  publisher = {ACM},
  doi       = {10.1145/1693453.1693477}
}
```

The software itself is archived on Zenodo, with DOI [10.5281/zenodo.25606699](https://doi.org/10.5281/zenodo.25606699). This DOI always points to the latest version; the Zenodo page also lists a DOI for each version. The metadata is in [CITATION.cff](CITATION.cff).

## RELATED WORK: polyphase filter bank implementations on CPUs and GPUs.

You can use the filter bank constants generated with this generator program to create a filter bank. I also worked on polyphase filter bank implementations for GPUs and multi-core processors. The code runs on Intel CPUs (written in C), NVIDIA (with Cuda) and AMD GPUs (with OpenCL), and on the simulated MicroGrid architecture. The source code for the filter banks is available here: https://vannieuwpoort.com/wp-content/uploads/2023/05/ppf.zip

For more information, see this paper:

Karel van der Veldt, Rob van Nieuwpoort, Ana Lucia Varbanescu and Chris Jesshope:\
A Polyphase Filter For GPUs And Multi-Core Processors\
First Workshop on High Performance Computing in Astronomy (AstroHPC 2012)\
In conjunction with the 21-st International ACM Symposium on High-Performance Parallel and Distributed Computing (HPDC 2012) June 19, 2012, Delft, the Netherlands.\
https://vannieuwpoort.com/wp-content/uploads/astro05-vanderveldt.pdf.

For more details on the implementation, you can also have a look at Karel’s master thesis:\
A Polyphase Filter For GPUs And Multi-Core Processors.\
https://vannieuwpoort.com/wp-content/uploads/Karel-van-der-Veldt.pdf


For more information on Polyphase filter banks in general, please see the paper by Harris et al.:

F.J. Harris ; C. Dick ; M. Rice\
Digital receivers and transmitters using polyphase filter banks for wireless communications\
IEEE Transactions on Microwave Theory and Techniques ( Volume: 51, Issue: 4, Apr 2003 )\
Page(s): 1395 - 1412\
April 2003\
DOI: 10.1109/TMTT.2003.809176
