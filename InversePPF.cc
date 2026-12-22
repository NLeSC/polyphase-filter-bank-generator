#include "InversePPF.h"
#include "FFTWPlannerLock.h"
#include "FilterBank.h"
#include "OversampledPPF.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <mutex>
#include <new>
#include <stdexcept>

using namespace std;

namespace pfb {

namespace {
}


// Solves the dense linear system M x = b (M is n x n, row major) by Gaussian
// elimination with partial pivoting. M and b are overwritten.
static vector<double> solve(vector<double> &M, vector<double> &b)
{
  size_t n = b.size();

  for (size_t col = 0; col < n; col++) {
    size_t pivot = col;
    for (size_t row = col + 1; row < n; row++) {
      if (fabs(M[row * n + col]) > fabs(M[pivot * n + col])) {
        pivot = row;
      }
    }
    if (M[pivot * n + col] == 0.0) {
      throw runtime_error("InversePPF: singular system while designing the synthesis filter");
    }
    if (pivot != col) {
      swap_ranges(M.begin() + col * n, M.begin() + (col + 1) * n, M.begin() + pivot * n);
      swap(b[col], b[pivot]);
    }

    for (size_t row = col + 1; row < n; row++) {
      double factor = M[row * n + col] / M[col * n + col];
      if (factor != 0.0) {
        for (size_t k = col; k < n; k++) {
          M[row * n + k] -= factor * M[col * n + k];
        }
        b[row] -= factor * b[col];
      }
    }
  }

  vector<double> x(n);
  for (size_t i = n; i-- > 0;) {
    double sum = b[i];
    for (size_t k = i + 1; k < n; k++) {
      sum -= M[i * n + k] * x[k];
    }
    x[i] = sum / M[i * n + i];
  }
  return x;
}


InversePPF::InversePPF(unsigned nrChannels, unsigned nrTaps, unsigned hop, unsigned nrFramesPerCall,
                       unsigned synthesisLength)
:
  nrChannels(nrChannels),
  nrTaps(nrTaps),
  hop(hop),
  nrFramesPerCall(nrFramesPerCall),
  delay(0),
  nrFramesSeen(0),
  fftIn(NULL),
  fftOut(NULL),
  plan(NULL)
{
  if (nrChannels == 0 || nrChannels % 2 != 0) {
    throw invalid_argument("InversePPF: nrChannels must be even");
  }
  if (hop == 0 || (hop != nrChannels && (nrChannels % hop != 0 || 2 * hop > nrChannels))) {
    throw invalid_argument("InversePPF: hop must be nrChannels, or a divisor of nrChannels of at most nrChannels / 2");
  }

  FilterBank filterBank(false, nrChannels, nrTaps, KAISER);
  vector<float> prototype = prototypeFilter(filterBank);
  vector<double> h(prototype.begin(), prototype.end());

  if (hop == nrChannels) {
    designMatched(h);
  } else {
    designLeastSquares(h, synthesisLength == 0 ? h.size() : synthesisLength);
  }

  overlapAdd.resize(synthesis.size());

  fftIn  = static_cast<fftwf_complex *>(fftwf_malloc(nrChannels * sizeof(fftwf_complex)));
  fftOut = static_cast<fftwf_complex *>(fftwf_malloc(nrChannels * sizeof(fftwf_complex)));
  if (fftIn == NULL || fftOut == NULL) {
    fftwf_free(fftIn);
    fftwf_free(fftOut);
    throw bad_alloc();
  }

  {
    lock_guard<mutex> lock(detail::fftwPlannerMutex());
    plan = fftwf_plan_dft_1d(nrChannels, fftIn, fftOut, FFTW_BACKWARD, FFTW_ESTIMATE);
  }
  if (plan == NULL) {
    fftwf_free(fftIn);
    fftwf_free(fftOut);
    throw runtime_error("InversePPF: cannot create FFTW plan");
  }
}


InversePPF::~InversePPF()
{
  {
    lock_guard<mutex> lock(detail::fftwPlannerMutex());
    fftwf_destroy_plan(plan);
  }
  fftwf_free(fftIn);
  fftwf_free(fftOut);
}


void InversePPF::reset()
{
  fill(overlapAdd.begin(), overlapAdd.end(), complex<double>(0.0, 0.0));
  nrFramesSeen = 0;
}


unsigned InversePPF::getDelay() const
{
  return delay;
}


const vector<double> &InversePPF::getSynthesisFilter() const
{
  return synthesis;
}


// How the analysis and synthesis combine (see the header for the conventions):
// output sample n is
//   (nrChannels / hop) * sum over j = n (mod nrChannels) of x[j] c[n - j + N - 1],
// where c is the convolution of the prototype h (length N) and the synthesis
// filter g, as long as g suppresses the images of the upsampled channels.
// So the chain is a pure delay if c is hop / nrChannels at one sample r and
// zero at every nrChannels-th sample from there, with r = N - 1 (mod nrChannels).
// The output is then delayed by r + 1 - hop samples.

// Critically sampled: g = h. Then c = h * h is not zero at the other multiples
// of nrChannels from its centre r = N - 1, so the chain isn't a pure delay; the
// best we can do is unity gain at the channel centres, where those samples of c
// add up in phase. So scale g such that they sum to 1.
void InversePPF::designMatched(const vector<double> &h)
{
  const int N = h.size(), C = nrChannels;
  double sum = 0.0;

  for (int r = (N - 1) % C; r < 2 * N - 1; r += C) {
    for (int i = max(0, r - N + 1); i <= min(r, N - 1); i++) {
      sum += h[i] * h[r - i];
    }
  }

  synthesis.resize(N);
  for (int i = 0; i < N; i++) {
    synthesis[i] = h[i] / sum;
  }

  delay = h.size() - nrChannels; // r = N - 1, so r + 1 - hop = N - nrChannels
}


// Oversampled: minimize the energy of g above the frequency where the first
// image of the upsampled channels starts, subject to the pure-delay conditions
// on c above. Solved as one linear system (Lagrange multipliers).
void InversePPF::designLeastSquares(const vector<double> &h, unsigned length)
{
  const unsigned N = h.size(), C = nrChannels;
  const unsigned Lc = N + length - 1;         // length of c = h * g
  const unsigned centre = (Lc - 1) / 2;

  // The pure-delay sample r: r = N - 1 (mod C), as close to the centre of c as possible.
  int steps = (int) lround(((double) centre - (N - 1)) / C);
  unsigned r = N - 1 + max(steps, 0) * C;

  vector<unsigned> rows;                       // the samples of c that are constrained
  for (unsigned row = r % C; row < Lc; row += C) {
    rows.push_back(row);
  }

  // The prototype passes frequencies up to about 0.7 / C cycles per sample
  // (from there it attenuates by about 88 dB). Upsampling by hop creates images
  // around multiples of 1 / hop, so g must suppress everything from
  // 1 / hop - 0.7 / C. The energy of g there is g^T Q g, with Q Toeplitz.
  const double stop = 1.0 / hop - 0.7 / C;
  vector<double> q(length);
  q[0] = 1.0 - 2.0 * stop;
  for (unsigned k = 1; k < length; k++) {
    q[k] = -sin(2.0 * std::numbers::pi * stop * k) / (std::numbers::pi * k);
  }

  // [ 2Q  A^T ] [ g      ]   [ 0 ]
  // [ A   0   ] [ lambda ] = [ e ]   with A g = the constrained samples of c.
  const size_t n = length + rows.size();
  vector<double> M(n * n, 0.0), b(n, 0.0);

  for (unsigned i = 0; i < length; i++) {
    for (unsigned j = 0; j < length; j++) {
      M[i * n + j] = 2.0 * q[i > j ? i - j : j - i];
    }
    M[i * n + i] += 1e-9; // Q is very ill-conditioned; this keeps the system solvable
  }

  for (size_t row = 0; row < rows.size(); row++) {
    for (unsigned k = 0; k < length; k++) {
      int tap = (int) rows[row] - (int) k;
      double a = tap >= 0 && tap < (int) N ? h[tap] : 0.0;
      M[(length + row) * n + k] = a;
      M[k * n + length + row] = a;
    }
    b[length + row] = rows[row] == r ? (double) hop / C : 0.0;
  }

  vector<double> x = solve(M, b);
  synthesis.assign(x.begin(), x.begin() + length);

  delay = r + 1 - hop;
}


void InversePPF::filter(const boost::multi_array<fcomplex, 2> &in, vector<fcomplex> &out)
{
  if (in.shape()[0] != nrChannels || in.shape()[1] != nrFramesPerCall) {
    throw invalid_argument("InversePPF::filter: input must be [nrChannels][nrFramesPerCall]");
  }
  if (out.size() != (size_t) nrFramesPerCall * hop) {
    throw invalid_argument("InversePPF::filter: output must have nrFramesPerCall * hop samples");
  }

  const unsigned N = nrChannels * nrTaps, period = 2 * nrChannels, length = synthesis.size();
  fcomplex *fftInData  = reinterpret_cast<fcomplex *>(fftIn);
  fcomplex *fftOutData = reinterpret_cast<fcomplex *>(fftOut);

  for (unsigned frame = 0; frame < nrFramesPerCall; frame++, nrFramesSeen++) {
    for (unsigned chan = 0; chan < nrChannels; chan++) {
      fftInData[chan] = in[chan][frame];
    }
    fftwf_execute(plan); // fftOutData[i] = sum_k in[k] exp(2 pi i k i / nrChannels)

    // This frame covers analysis samples from n = frame * hop + hop - N on.
    // The modulation and the factor (-1)^n depend on n modulo 2 * nrChannels.
    long long first = (long long) ((nrFramesSeen * hop) % period) + hop - (long long) (N % period);
    unsigned idx = (unsigned) (((first % period) + period) % period);

    for (unsigned k = 0; k < length; k++) {
      complex<double> v = fftOutData[idx % nrChannels];
      overlapAdd[k] += synthesis[k] * (idx % 2 == 0 ? v : -v);
      idx = idx + 1 == period ? 0 : idx + 1;
    }

    // The first `hop` samples are complete: no later frame reaches them.
    for (unsigned i = 0; i < hop; i++) {
      out[frame * hop + i] = fcomplex(overlapAdd[i]);
    }
    move(overlapAdd.begin() + hop, overlapAdd.end(), overlapAdd.begin());
    fill(overlapAdd.end() - hop, overlapAdd.end(), complex<double>(0.0, 0.0));
  }
}

} // namespace pfb
