#ifndef PPF_H
#define PPF_H

#include "FilterBank.h"
#include "FIR.h"

#include <boost/multi_array.hpp>
#include <fftw3.h>


namespace pfb {

class PPF
{
  public:
    PPF(unsigned nrChannels, unsigned nrTaps, unsigned nrSamplesPerIntegration, bool verbose);
    ~PPF();

    // A PPF owns FFTW buffers and a plan, so it can't be copied.
    PPF(const PPF &) = delete;
    PPF &operator=(const PPF &) = delete;

   // in = 1D array of size nrSamplesPerIntegration * nrChannels
   // out = [nrChannels][nrSamplesPerIntegration]
   void filter(const std::vector<fcomplex> &in, boost::multi_array<fcomplex, 2> &out); 

  private:
    void init_fft(), destroy_fft();
 
    const unsigned nrSamplesPerIntegration;
    const unsigned nrChannels;
    const unsigned nrTaps;
    FilterBank     filterBank;
    std::vector<FIR> FIRs; // [nrChannels]

    // FFT input and output for one time step, [nrChannels] each. Both come from
    // fftwf_malloc, so they are aligned for FFTW's SIMD code, and the plan always
    // runs on these same buffers.
    fftwf_complex *fftIn, *fftOut;
    fftwf_plan FFTWPlan;
};

} // namespace pfb

#endif // PPF_H
