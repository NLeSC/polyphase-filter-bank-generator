#ifndef PFB_FIR_H
#define PFB_FIR_H

#include "Types.h"

#include <span>
#include <vector>

namespace pfb {

// A FIR filter for a stream of complex samples:
//   y[n] = sum_k weights[k] x[n - k]
// so weights[0] multiplies the newest sample. The samples before the first
// one are zero.
class FIR
{
  public:
    // Throws std::invalid_argument if weights is empty.
    explicit FIR(std::span<const float> weights);

    // Replaces the weights; keeps the samples seen so far.
    // Throws std::invalid_argument if the number of weights differs.
    void setWeights(std::span<const float> weights);

    // Forget all samples so far, as if newly constructed.
    void reset();

    unsigned getNrTaps() const;

    fcomplex processNextSample(fcomplex sample);

  private:
    std::vector<float> weights;      // [nrTaps]
    std::vector<fcomplex> delayLine; // [nrTaps]: delayLine[k] = x[n - k]
};

} // namespace pfb

#endif // PFB_FIR_H
