#include "pfb/FIR.h"

#include <algorithm>
#include <stdexcept>

namespace pfb {

FIR::FIR(std::span<const float> weights)
:
  weights(weights.begin(), weights.end()),
  delayLine(weights.size())
{
  if (weights.empty()) {
    throw std::invalid_argument("FIR: there must be at least one weight");
  }
}


void FIR::setWeights(std::span<const float> newWeights)
{
  if (newWeights.size() != weights.size()) {
    throw std::invalid_argument("FIR::setWeights: the number of weights must stay the same");
  }
  std::copy(newWeights.begin(), newWeights.end(), weights.begin());
}


void FIR::reset()
{
  std::fill(delayLine.begin(), delayLine.end(), fcomplex(0, 0));
}


unsigned FIR::getNrTaps() const
{
  return weights.size();
}


fcomplex FIR::processNextSample(fcomplex sample)
{
  fcomplex sum = sample * weights[0];
  delayLine[0] = sample;

  for (unsigned tap = weights.size(); -- tap > 0;) {
    sum += weights[tap] * delayLine[tap];
    delayLine[tap] = delayLine[tap - 1];
  }

  return sum;
}

} // namespace pfb
