#include "PPF.h"
#include "FFTWPlannerLock.h"

#include <complex>
#include <cmath>
#include <stdexcept>
#include <mutex>
#include <new>

namespace pfb {


PPF::PPF(unsigned nrChannels, unsigned nrTaps, unsigned nrSamplesPerIntegration, bool verbose)
:
  nrSamplesPerIntegration(nrSamplesPerIntegration),
  nrChannels(nrChannels),
  nrTaps(nrTaps),
  filterBank(verbose, nrChannels, nrTaps, KAISER),
  FIRs(nrChannels),
  fftIn(NULL),
  fftOut(NULL),
  FFTWPlan(NULL)
{
  init_fft();

  // The commutator in filter() gives channel chan the samples time * nrChannels + chan.
  // With that ordering, each FIR filter needs its taps in reverse order (see FIR.h).
  filterBank.reverseTaps();

  // In CEP, the first subband is from -98 KHz to 98 KHz, rather than from 0 to 195 KHz.
  // To avoid that the FFT outputs the channels in the wrong order (from 128 to
  // 255 followed by channels 0 to 127), we multiply each second FFT input by -1.
  // This is efficiently achieved by negating the FIR filter constants of all
  // uneven FIR filters.
  filterBank.negateWeights();

  // Init the FIR filters themselves with the weights of the filterbank.
  for (unsigned chan = 0; chan < nrChannels; chan ++) {
    FIRs[chan].init(nrTaps, verbose);
    FIRs[chan].setWeights(filterBank.getWeights(chan));
  }
}


PPF::~PPF()
{
  destroy_fft();
}


void PPF::init_fft()
{
  fftIn  = static_cast<fftwf_complex *>(fftwf_malloc(nrChannels * sizeof(fftwf_complex)));
  fftOut = static_cast<fftwf_complex *>(fftwf_malloc(nrChannels * sizeof(fftwf_complex)));

  if (fftIn == NULL || fftOut == NULL) {
    destroy_fft();
    throw std::bad_alloc();
  }

  {
    std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
    FFTWPlan = fftwf_plan_dft_1d(nrChannels, fftIn, fftOut, FFTW_FORWARD, FFTW_ESTIMATE);
  }

  if (FFTWPlan == NULL) {
    destroy_fft();
    throw std::runtime_error("PPF: cannot create FFTW plan");
  }
}


void PPF::destroy_fft()
{
  if (FFTWPlan != NULL) {
    std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
    fftwf_destroy_plan(FFTWPlan);
  }
  if (fftIn != NULL) {
    fftwf_free(fftIn);
  }
  if (fftOut != NULL) {
    fftwf_free(fftOut);
  }
  FFTWPlan = NULL;
  fftIn = fftOut = NULL;
}


void PPF::filter(const std::vector<fcomplex> &in, boost::multi_array<fcomplex, 2> &out)
{
  if (in.size() != (size_t) nrSamplesPerIntegration * nrChannels) {
    throw std::invalid_argument("PPF::filter: input must have nrSamplesPerIntegration * nrChannels samples");
  }
  if (out.shape()[0] != nrChannels || out.shape()[1] != nrSamplesPerIntegration) {
    throw std::invalid_argument("PPF::filter: output must be [nrChannels][nrSamplesPerIntegration]");
  }

  // The input is one time series. A commutator hands out the samples in turn:
  // sample time * nrChannels + chan goes to the FIR filter of channel chan.
  // The FIR filters keep their own history, so consecutive calls continue the
  // same stream.
  fcomplex *fftInData  = reinterpret_cast<fcomplex *>(fftIn);
  fcomplex *fftOutData = reinterpret_cast<fcomplex *>(fftOut);

  for (unsigned time = 0; time < nrSamplesPerIntegration; time ++) {
    for (unsigned chan = 0; chan < nrChannels; chan ++) {
      fftInData[chan] = FIRs[chan].processNextSample(in[time * nrChannels + chan]);
    }

    fftwf_execute(FFTWPlan);

    for (unsigned chan = 0; chan < nrChannels; chan ++) {
      out[chan][time] = fftOutData[chan];
    }
  }
}

} // namespace pfb
