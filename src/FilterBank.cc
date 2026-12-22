#include "pfb/FilterBank.h"
#include "FFT.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

using namespace std;

namespace pfb {

namespace {

// Returns the first power of two higher than or equal to n.
unsigned nextPowerOfTwo(unsigned n)
{
  unsigned p;

  for (p = 1; p < n; p <<= 1)
    ;

  return p;
}


// Hamming window function
void hamming(unsigned n, double d[])
{
  if (n == 1) {
    d[0] = 1.0;
    return;
  }

  unsigned m = n - 1;

  for (unsigned i = 0; i < n; i++) {
    d[i] = 0.54 - 0.46 * cos((2.0 * numbers::pi * i) / m);
  }
}


// Blackman window function
void blackman(unsigned n, double d[])
{
  if (n == 1) {
    d[0] = 1.0;
    return;
  }

  unsigned m = n - 1;

  for (unsigned i = 0; i < n; i++) {
    double k = (double) i / m;
    d[i] = 0.42 - 0.5 * cos(2.0 * numbers::pi * k) + 0.08 * cos(4.0 * numbers::pi * k);
  }
}


// Gaussian window function
// Like MATLAB's and Octave's gausswin(n, a): the outermost samples are a
// standard deviations from the centre, so their value is exp(-a^2 / 2).
void gaussian(unsigned n, double a, double d[])
{
  if (n == 1) {
    d[0] = 1.0;
    return;
  }

  unsigned index = 0;

  const int last = (int) n - 1; // signed, so the comparison below doesn't convert i to unsigned
  for (int i = -last; i <= last; i += 2) {
    d[index++] = exp(-0.5 * pow((a / last * i), 2));
  }
}


// Compute the modified Bessel function I_0(x) for any real x.
// This method was taken from the ROOT package, See http://root.cern.ch/root.
// It was released under the GNU LESSER GENERAL PUBLIC LICENSE Version 2.1
double besselI0(double x)
{
  // Parameters of the polynomial approximation
  const double p1 = 1.0, p2 = 3.5156229, p3 = 3.0899424, p4 = 1.2067492, p5 = 0.2659732, p6 = 3.60768e-2, p7 = 4.5813e-3;

  const double q1 = 0.39894228, q2 = 1.328592e-2, q3 = 2.25319e-3, q4 = -1.57565e-3, q5 = 9.16281e-3, q6 = -2.057706e-2, q7 = 2.635537e-2, q8 = -1.647633e-2,
      q9 = 3.92377e-3;

  const double k1 = 3.75;
  double ax = fabs(x);

  double y = 0, result = 0;

  if (ax < k1) {
    double xx = x / k1;
    y = xx * xx;
    result = p1 + y * (p2 + y * (p3 + y * (p4 + y * (p5 + y * (p6 + y * p7)))));
  } else {
    y = k1 / ax;
    result = (exp(ax) / sqrt(ax)) * (q1 + y * (q2 + y * (q3 + y * (q4 + y * (q5 + y * (q6 + y * (q7 + y * (q8 + y * q9))))))));
  }

  return result;
}


// Kaiser window function
void kaiser(unsigned n, double beta, double d[])
{
  if (n == 1) {
    d[0] = 1.0;
    return;
  }

  unsigned m = n - 1;

  for (unsigned i = 0; i < n; i++) {
    double k = 2.0 * beta / m * sqrt((double) i * (m - i));
    d[i] = besselI0(k) / besselI0(beta);
  }
}


// One-dimensional interpolation. Interpolate Y, defined at the points X,
// at N evenly spaced points between 0 and 1. The sample points X must be strictly monotonic
void interpolate(const double x[], const double y[], unsigned xlen, unsigned n, double result[])
{
  unsigned nextX = 0;
  unsigned index = 0;

  for (double interpolatedX = 0; interpolatedX <= 1.0; interpolatedX += 1.0 / (n - 1), index++) {
    while (x[nextX] <= interpolatedX && nextX < xlen - 1)
      nextX++;

    if (nextX == 0) {
      throw logic_error("FilterBank: interpolate: x must start at 0");
    }

    double prevXVal = x[nextX - 1];
    double nextXVal = x[nextX];
    double prevYVal = y[nextX - 1];
    double nextYVal = y[nextX];

    // A zero-width interval (two equal X breakpoints, e.g. when a filter
    // passband edge reaches 1.0) would make this division 0/0 = NaN.  Such a
    // segment contributes nothing; use its left value instead of NaN.
    double rc = nextXVal == prevXVal ? 0.0 : (nextYVal - prevYVal) / (nextXVal - prevXVal);

    double newVal = prevYVal + (interpolatedX - prevXVal) * rc;
    result[index] = newVal;
  }
}


// Compute the filter, similar to Octave's fir2(n, f, m, grid_n, ramp_n, window);
// Window and result must be of size n+1.
// grid_n: length of ideal frequency response function
// ramp_n: transition width for jumps in filter response
// defaults to grid_n/20; a wider ramp gives wider transitions
// but has better stopband characteristics.
void generateFirFilter(unsigned n, double w, const double window[], double result[])
{
  // make sure grid is big enough for the window
  // the grid must be at least (n+1)/2
  // for all filters where the order is a power of two minus 1, grid_n = n+1;
  unsigned grid_n = nextPowerOfTwo(n + 1);

  // Ideal low-pass response with a brick-wall cutoff at w (1 below w, 0 from w on).
  // This is equivalent to Octave's fir2(n, [0 w w 1], [1 1 0 0], grid_n, 0, window),
  // i.e. without transition ramps: the window alone shapes the transition band.
  // Don't add fir2's ramps: their width is a fixed fraction of the grid, not of w,
  // so for more than a few channels they eat most of the passband.
  double f[] = { 0.0, w, w, 1.0 };
  double m[] = { 1.0, 1.0, 0.0, 0.0 };

  // grid is a 1-D array with grid_n+1 points. Values are 1 in filter passband, 0 otherwise
  vector<double> grid(grid_n + 1);

  // interpolate between grid points
  interpolate(f, m, 4 /* length of f and m arrays */, grid_n + 1, &grid[0]);

  // the grid we do an ifft on is:
  // grid appended with grid_n*2 zeros
  // appended with original grid values from indices grid_n..2, i.e., the values in reverse order
  // (note, arrays start at 1 in octave!)
  // the input for the ifft is of size 4*grid_n
  // input = [grid ; zeros(grid_n*2,1) ;grid(grid_n:-1:2)];
  detail::FFT fft(grid_n * 4, detail::FFT::Backward);
  fcomplex *input = fft.input();
  const fcomplex *output = fft.output();

  // copy first part of grid
  for (unsigned i = 0; i < grid_n + 1; i++) {
    input[i] = fcomplex(grid[i], 0.0f);
  }

  // append zeros
  for (unsigned i = grid_n + 1; i <= grid_n * 3; i++) {
    input[i] = fcomplex(0.0f, 0.0f);
  }

  // now append the grid in reverse order
  for (unsigned i = grid_n - 1, index = 0; i >= 1; i --, index ++) {
    input[grid_n * 3 + 1 + index] = fcomplex(grid[i], 0.0f);
  }

  fft.execute();

  //                        half                   end
  // 1 2       n+1          2(n+1)      3(n+1)     4(n+1)
  //                                    x x x x x x x x x     # last quarter
  //   x x x x x x                                            # first quarter

  // last_quarter  = b([end-n+1:2:end]); # the size is only 1/8, since we skip half of the elements
  // first_quarter = b(2:2:(n+1));       # the size is only 1/8, since we skip half of the elements

  unsigned index = 0;

  for (unsigned i = 4 * grid_n - n; i < 4 * grid_n; i += 2) {
    result[index] = output[i].real();
    index++;
  }

  for (unsigned i = 1; i <= n; i += 2) {
    result[index] = output[i].real();
    index++;
  }

  // multiply with window
  for (unsigned i = 0; i <= n; i++) {
    result[i] *= window[i];
  }

  // normalize
  double factor = result[n / 2];
  for (unsigned i = 0; i <= n; i++) {
    result[i] /= factor;
  }
}

} // namespace


const char *toString(WindowType windowType)
{
  switch (windowType) {
  case WindowType::Hamming:  return "Hamming";
  case WindowType::Blackman: return "Blackman";
  case WindowType::Gaussian: return "Gaussian";
  case WindowType::Kaiser:   return "Kaiser";
  }
  return "unknown";
}


optional<WindowType> windowTypeFromString(string_view name)
{
  for (WindowType type : { WindowType::Hamming, WindowType::Blackman, WindowType::Gaussian, WindowType::Kaiser }) {
    string_view candidate = toString(type);
    if (equal(name.begin(), name.end(), candidate.begin(), candidate.end(),
              [](char a, char b) { return tolower((unsigned char) a) == tolower((unsigned char) b); })) {
      return type;
    }
  }
  return nullopt;
}


FilterBank::FilterBank(unsigned nrChannels, unsigned nrTaps, WindowType windowType)
:
  nrChannels(nrChannels), nrTaps(nrTaps), windowType(windowType)
{
  if (nrChannels == 0 || nrTaps == 0) {
    throw invalid_argument("FilterBank: nrChannels and nrTaps must be at least 1");
  }

  unsigned n = nrChannels * nrTaps;
  vector<double> window(n);

  switch (windowType) {
  case WindowType::Hamming:
    hamming(n, &window[0]);
    break;

  case WindowType::Blackman:
    blackman(n, &window[0]);
    break;

  case WindowType::Gaussian:
    gaussian(n, 3.5 /* alpha */, &window[0]);
    break;

  case WindowType::Kaiser:
    // The beta parameter is found in matlab / octave with
    // [n,Wn,bta,filtype]=kaiserord([fsin/channels 1.4*fsin/channels],[1 0],[10^(0.5/20) 10^(-91/20)],fsin);
    // where fsin is the sample freq
    kaiser(n, 9.0695 /* beta */, &window[0]);
    break;

  default:
    throw invalid_argument("FilterBank: unknown window type");
  }

  vector<double> result(n);
  generateFirFilter(n - 1, 1.0 / nrChannels, &window[0], &result[0]);

  weights.resize(n);

  unsigned index = 0;
  for (unsigned tap = 0; tap < nrTaps; tap++) {
    for (unsigned channel = 0; channel < nrChannels; channel++) {
      // Correct total power.
      // we use the 256 channel case as a reference, so we
      // multiply by 256, and divide by the number of channels
      weights[channel * nrTaps + tap] = result[index] * 256.0 / nrChannels;
      index++;
    }
  }
}


unsigned FilterBank::getNrChannels() const
{
  return nrChannels;
}


unsigned FilterBank::getNrTaps() const
{
  return nrTaps;
}


WindowType FilterBank::getWindowType() const
{
  return windowType;
}


span<float> FilterBank::getWeights(unsigned channel)
{
  return span<float>(weights).subspan(channel * nrTaps, nrTaps);
}


span<const float> FilterBank::getWeights(unsigned channel) const
{
  return span<const float>(weights).subspan(channel * nrTaps, nrTaps);
}


span<float> FilterBank::getWeights()
{
  return weights;
}


span<const float> FilterBank::getWeights() const
{
  return weights;
}


vector<float> FilterBank::getPrototypeFilter() const
{
  vector<float> h(weights.size());

  for (unsigned tap = 0; tap < nrTaps; tap++) {
    for (unsigned channel = 0; channel < nrChannels; channel++) {
      h[tap * nrChannels + channel] = weights[channel * nrTaps + tap];
    }
  }
  return h;
}


void FilterBank::reverseTaps()
{
  for (unsigned channel = 0; channel < nrChannels; channel++) {
    reverse(weights.begin() + channel * nrTaps, weights.begin() + (channel + 1) * nrTaps);
  }
}


void FilterBank::negateWeights()
{
  for (unsigned channel = 1; channel < nrChannels; channel += 2) {
    for (float &weight : getWeights(channel)) {
      weight = -weight;
    }
  }
}

} // namespace pfb
