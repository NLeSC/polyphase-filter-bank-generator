// The server of the web demo: it serves the page in web/static, and computes
// the data for its plots with the pfb library.
//
// Usage: pfb-web-demo [port]
//
// It listens on this machine only (127.0.0.1).
//
//   GET /api/filter?channels=32&taps=16
//     The prototype filter for each window type, and its frequency response:
//     { "channels", "taps", "pointsPerChannel",
//       "windows": [ { "name", "coefficients": [...], "response": [...],
//                      "edge", "nextCentre", "worstBeyond" } ] }
//     response[i] is the gain in dB, relative to the gain at frequency 0, at
//     i / pointsPerChannel channel widths from the channel centre.
//
//   GET /api/channelize?channels=32&taps=16&frequency=0.104
//     Sends a signal of one frequency, in cycles per sample from -0.5 to 0.5,
//     through a PPF with each window type, and through a plain FFT:
//     { "channels", "taps", "frequency",
//       "banks": [ { "name", "power": [...] } ] }
//     power[k] is the power in channel k, in dB relative to a signal at the
//     centre of a channel. The channels are in the order of PPF.
//
//   GET /api/reconstruct?channels=32&taps=16&frequency=0.104&windows=Hamming,Kaiser
//     Splits a signal of one frequency into channels and combines them again,
//     both critically sampled and 2x oversampled:
//     { "channels", "taps", "frequency", "original": [...],
//       "banks": [ { "name", "critical": RESULT, "oversampled": RESULT } ] }
//     where RESULT is { "signal": [...], "error", "errors": [...] }.
//     original and signal are the real parts of the same piece of the input and
//     the output. error is the power of their difference, in dB relative to the
//     signal. errors[i] is the error for a signal at i / (2 * (size - 1))
//     channel widths from a channel centre; it is the same for every channel.

#include "pfb/FFTWPlannerLock.h"
#include "pfb/FilterBank.h"
#include "pfb/InversePPF.h"
#include "pfb/OversampledPPF.h"
#include "pfb/PPF.h"

#include "httplib.h"

#include <fftw3.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <future>
#include <map>
#include <memory>
#include <mutex>
#include <numbers>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using namespace std;
using namespace pfb;


// Limits on what a request can ask for, to keep the page responsive.
static const unsigned MIN_CHANNELS = 4, MAX_CHANNELS = 1024;
static const unsigned MIN_TAPS = 4, MAX_TAPS = 256;
static const unsigned MAX_COEFFICIENTS = 16384;

// The part of the response that is sent, in channel widths.
static const unsigned RESPONSE_RANGE = 4;

// Designing the oversampled synthesis filter takes time proportional to the cube
// of the number of coefficients: some 0.2 s for this many.
static const unsigned MAX_RECONSTRUCT_COEFFICIENTS = 1024;

// The number of samples of the signals that is sent.
static const unsigned SIGNAL_LENGTH = 64;

// The curves through these samples have this many points per sample.
static const unsigned CURVE_POINTS = 8;

// The number of frequencies from a channel centre to its edge, both included.
static const unsigned ERROR_POINTS = 33;

static const double MIN_DB = -200.0;

static const WindowType ALL_WINDOWS[] = { WindowType::Hamming, WindowType::Blackman, WindowType::Gaussian, WindowType::Kaiser };


static optional<unsigned> parseUnsigned(const string &text)
{
  unsigned value = 0;
  auto [end, error] = from_chars(text.data(), text.data() + text.size(), value);
  if (error != errc() || end != text.data() + text.size()) {
    return nullopt;
  }
  return value;
}


static optional<double> parseDouble(const string &text)
{
  double value = 0.0;
  auto [end, error] = from_chars(text.data(), text.data() + text.size(), value);
  if (error != errc() || end != text.data() + text.size() || !isfinite(value)) {
    return nullopt;
  }
  return value;
}


static double toDB(double gain)
{
  return max(MIN_DB, 20.0 * log10(gain));
}


// The gain of the filter in dB relative to frequency 0, at frequencies
// i / size cycles per sample, for i = 0 .. size / 2.
static vector<double> responseInDB(const vector<float> &filter, unsigned size)
{
  vector<float> in(size, 0.0f);
  vector<complex<float>> out(size / 2 + 1);

  fftwf_plan plan;
  {
    lock_guard<mutex> lock(fftwPlannerMutex());
    plan = fftwf_plan_dft_r2c_1d(size, in.data(), reinterpret_cast<fftwf_complex *>(out.data()), FFTW_ESTIMATE);
  }
  if (plan == nullptr) {
    throw runtime_error("cannot create an FFTW plan");
  }
  copy(filter.begin(), filter.end(), in.begin());
  fftwf_execute(plan);
  {
    lock_guard<mutex> lock(fftwPlannerMutex());
    fftwf_destroy_plan(plan);
  }

  vector<double> dB(out.size());
  const double reference = abs(out[0]);
  for (size_t i = 0; i < out.size(); i++) {
    dB[i] = toDB(abs(out[i]) / reference);
  }
  return dB;
}


static void append(string &json, const char *format, double value)
{
  char text[40];
  snprintf(text, sizeof text, format, value);
  json += text;
}


template <typename T>
static void appendArray(string &json, const char *format, const T *values, size_t size)
{
  json += '[';
  for (size_t i = 0; i < size; i++) {
    if (i > 0) json += ',';
    append(json, format, values[i]);
  }
  json += ']';
}


static string filterJSON(unsigned channels, unsigned taps)
{
  // A multiple of channels, so that channel edges and centres fall exactly on
  // a point, and enough points per side lobe to zoom in on them.
  const unsigned pointsPerChannel = max(512u, 8 * taps);
  const unsigned size = channels * pointsPerChannel;

  string json = "{\"channels\":" + to_string(channels) + ",\"taps\":" + to_string(taps)
              + ",\"pointsPerChannel\":" + to_string(pointsPerChannel) + ",\"windows\":[";

  bool first = true;
  for (WindowType window : ALL_WINDOWS) {
    const vector<float> filter = FilterBank(channels, taps, window).getPrototypeFilter();
    const vector<double> dB = responseInDB(filter, size);
    const size_t nrPoints = min<size_t>(dB.size(), RESPONSE_RANGE * pointsPerChannel + 1);

    if (!first) json += ',';
    first = false;
    json += string("{\"name\":\"") + toString(window) + "\",\"coefficients\":";
    appendArray(json, "%.9g", filter.data(), filter.size());
    json += ",\"response\":";
    appendArray(json, "%.4f", dB.data(), nrPoints);
    json += ",\"edge\":";
    append(json, "%.2f", dB[pointsPerChannel / 2]);
    json += ",\"nextCentre\":";
    append(json, "%.2f", dB[pointsPerChannel]);
    json += ",\"worstBeyond\":"; // up to the Nyquist frequency, not only what is sent
    append(json, "%.2f", *max_element(dB.begin() + pointsPerChannel, dB.end()));
    json += '}';
  }
  return json + "]}";
}


// A signal of one frequency, in cycles per sample.
static vector<fcomplex> makeTone(double frequency, size_t length)
{
  vector<fcomplex> tone(length);
  for (size_t n = 0; n < length; n++) {
    const double cycles = frequency * n;
    tone[n] = polar(1.0f, (float) (2.0 * numbers::pi * (cycles - floor(cycles))));
  }
  return tone;
}


// The power of a signal of one frequency in each channel of a PPF.
static vector<double> channelizeWithPPF(unsigned channels, unsigned taps, WindowType window, double frequency)
{
  // The filters are filled after `taps` frames; from then on the power of a
  // single frequency is the same in every frame, so the last one will do.
  const unsigned frames = taps + 1;
  vector<fcomplex> out(channels * frames);
  PPF(channels, taps, frames, window).filter(makeTone(frequency, out.size()), out);

  const vector<float> filter = FilterBank(channels, taps, window).getPrototypeFilter();
  const double reference = accumulate(filter.begin(), filter.end(), 0.0);

  vector<double> power(channels);
  for (unsigned k = 0; k < channels; k++) {
    power[k] = toDB(abs(out[k * frames + frames - 1]) / reference);
  }
  return power;
}


// The same for a plain FFT of `channels` samples, with the channels in the
// order of PPF.
static vector<double> channelizeWithFFT(unsigned channels, double frequency)
{
  vector<fcomplex> data = makeTone(frequency, channels);
  auto *buffer = reinterpret_cast<fftwf_complex *>(data.data());

  fftwf_plan plan;
  {
    lock_guard<mutex> lock(fftwPlannerMutex());
    plan = fftwf_plan_dft_1d(channels, buffer, buffer, FFTW_FORWARD, FFTW_ESTIMATE); // keeps the data
  }
  if (plan == nullptr) {
    throw runtime_error("cannot create an FFTW plan");
  }
  fftwf_execute(plan);
  {
    lock_guard<mutex> lock(fftwPlannerMutex());
    fftwf_destroy_plan(plan);
  }

  vector<double> power(channels);
  for (unsigned k = 0; k < channels; k++) {
    power[k] = toDB(abs(data[(k + channels / 2) % channels]) / channels);
  }
  return power;
}


static string channelizeJSON(unsigned channels, unsigned taps, double frequency)
{
  string json = "{\"channels\":" + to_string(channels) + ",\"taps\":" + to_string(taps) + ",\"frequency\":";
  append(json, "%.9g", frequency);
  json += ",\"banks\":[";

  auto appendBank = [&json](const char *name, const vector<double> &power) {
    json += string("{\"name\":\"") + name + "\",\"power\":";
    appendArray(json, "%.2f", power.data(), power.size());
    json += '}';
  };
  for (WindowType window : ALL_WINDOWS) {
    appendBank(toString(window), channelizeWithPPF(channels, taps, window, frequency));
    json += ',';
  }
  appendBank("Plain FFT", channelizeWithFFT(channels, frequency));
  return json + "]}";
}


// The real part of the smooth curve through the output for makeTone(frequency),
// from the sample where `actual` and `expected` start, up to SIGNAL_LENGTH - 1
// samples later. The output divided by the input repeats every `period` samples.
// So the output is a sum of `period` tones, 1 / period apart, and the curve is that
// sum between the samples, with every tone at its frequency from -0.5 to 0.5.
static vector<float> makeCurve(const fcomplex *actual, const fcomplex *expected, unsigned period, double frequency)
{
  vector<double> curve((SIGNAL_LENGTH - 1) * CURVE_POINTS + 1);
  for (unsigned k = 0; k < period; k++) {
    complex<double> amplitude = 0.0;
    for (unsigned n = 0; n < period; n++) {
      const complex<double> ratio = complex<double>(actual[n]) * conj(complex<double>(expected[n])); // |expected| is 1
      amplitude += ratio * polar(1.0 / period, -2.0 * numbers::pi * (k * n % period) / period);
    }
    amplitude *= complex<double>(expected[0]);

    double toneFrequency = frequency;
    if (k > 0) {
      toneFrequency += (double) k / period;
      toneFrequency -= round(toneFrequency);
    }
    for (size_t i = 0; i < curve.size(); i++) {
      curve[i] += (amplitude * polar(1.0, 2.0 * numbers::pi * toneFrequency * i / CURVE_POINTS)).real();
    }
  }
  return vector<float>(curve.begin(), curve.end());
}


// A PPF followed by its inverse.
class RoundTrip
{
  public:
    RoundTrip(unsigned channels, unsigned taps, unsigned hop, WindowType window)
    :
      channels(channels),
      // The input that is compared starts at `start`. The matching output comes
      // getDelay() samples later, when nothing from before this call is left.
      start((taps + 2) * channels),
      compared((max(SIGNAL_LENGTH, channels) + channels - 1) / channels * channels),
      length(2 * taps * channels + 2 * channels + compared),
      analysis(channels, taps, hop, length / hop, window),
      synthesis(channels, taps, hop, length / hop, window)
    {
      errors.reserve(ERROR_POINTS);
      for (unsigned i = 0; i < ERROR_POINTS; i++) {
        errors.push_back(run((double) i / (2 * (ERROR_POINTS - 1) * channels), false).error);
      }
    }

    struct Result {
      vector<float> original, signal;           // SIGNAL_LENGTH samples
      vector<float> originalCurve, signalCurve; // CURVE_POINTS per sample
      double error;
    };

    // Not const, and not thread-safe: the filters keep a history.
    Result run(double frequency, bool withCurves = true)
    {
      const vector<fcomplex> in = makeTone(frequency, length);
      vector<fcomplex> split(channels * analysis.getNrFramesPerCall()), out(length);
      analysis.filter(in, split);
      synthesis.filter(split, out);

      // The error repeats every `channels` samples, and `compared` is a multiple.
      Result result;
      double power = 0.0;
      for (unsigned i = 0; i < compared; i++) {
        const fcomplex expected = in[start + i], actual = out[start + i + synthesis.getDelay()];
        power += norm(complex<double>(actual) - complex<double>(expected));
        if (i < SIGNAL_LENGTH) {
          result.original.push_back(expected.real());
          result.signal.push_back(actual.real());
        }
      }
      result.error = toDB(sqrt(power / compared)); // the signal has power 1
      if (withCurves) {
        const fcomplex *expected = &in[start], *actual = &out[start + synthesis.getDelay()];
        result.originalCurve = makeCurve(expected, expected, 1, frequency);
        result.signalCurve = makeCurve(actual, expected, channels, frequency);
      }
      return result;
    }

    const vector<double> &getErrors() const { return errors; }

  private:
    unsigned channels, start, compared, length;
    OversampledPPF analysis;
    InversePPF synthesis;
    vector<double> errors;
};


struct RoundTrips {
  RoundTrips(unsigned channels, unsigned taps, WindowType window)
  :
    critical(channels, taps, channels, window), oversampled(channels, taps, channels / 2, window)
  {
  }

  mutex lock; // hold this while using them
  RoundTrip critical, oversampled;
};


// These take long to make, so keep the ones we have.
static shared_ptr<RoundTrips> getRoundTrips(unsigned channels, unsigned taps, WindowType window)
{
  static mutex cacheLock;
  static map<tuple<unsigned, unsigned, WindowType>, shared_ptr<RoundTrips>> cache;
  const auto key = make_tuple(channels, taps, window);
  {
    lock_guard<mutex> guard(cacheLock);
    if (const auto found = cache.find(key); found != cache.end()) {
      return found->second;
    }
  }

  auto roundTrips = make_shared<RoundTrips>(channels, taps, window);

  lock_guard<mutex> guard(cacheLock);
  if (cache.size() >= 256) {
    cache.clear();
  }
  cache[key] = roundTrips;
  return roundTrips;
}


static string reconstructJSON(unsigned channels, unsigned taps, double frequency, const vector<WindowType> &windows)
{
  struct Results {
    RoundTrip::Result critical, oversampled;
    vector<double> criticalErrors, oversampledErrors;
  };

  vector<future<Results>> futures;
  for (WindowType window : windows) {
    futures.push_back(async(launch::async, [=] {
      const auto roundTrips = getRoundTrips(channels, taps, window);
      lock_guard<mutex> guard(roundTrips->lock);
      return Results { roundTrips->critical.run(frequency), roundTrips->oversampled.run(frequency),
                       roundTrips->critical.getErrors(), roundTrips->oversampled.getErrors() };
    }));
  }

  string json = "{\"channels\":" + to_string(channels) + ",\"taps\":" + to_string(taps) + ",\"frequency\":";
  append(json, "%.9g", frequency);

  auto appendResult = [&json](const char *name, const RoundTrip::Result &result, const vector<double> &errors) {
    json += string(",\"") + name + "\":{\"signal\":";
    appendArray(json, "%.5f", result.signal.data(), result.signal.size());
    json += ",\"curve\":";
    appendArray(json, "%.4f", result.signalCurve.data(), result.signalCurve.size());
    json += ",\"error\":";
    append(json, "%.2f", result.error);
    json += ",\"errors\":";
    appendArray(json, "%.2f", errors.data(), errors.size());
    json += '}';
  };

  string original = "[]", originalCurve = "[]", banks;
  for (size_t i = 0; i < windows.size(); i++) {
    const Results results = futures[i].get();
    if (i == 0) {
      original.clear();
      appendArray(original, "%.5f", results.critical.original.data(), results.critical.original.size());
      originalCurve.clear();
      appendArray(originalCurve, "%.4f", results.critical.originalCurve.data(), results.critical.originalCurve.size());
    }
    swap(json, banks);
    json += string(i > 0 ? "," : "") + "{\"name\":\"" + toString(windows[i]) + '"';
    appendResult("critical", results.critical, results.criticalErrors);
    appendResult("oversampled", results.oversampled, results.oversampledErrors);
    json += '}';
    swap(json, banks);
  }
  return json + ",\"original\":" + original + ",\"originalCurve\":" + originalCurve + ",\"banks\":[" + banks + "]}";
}


struct Size {
  unsigned channels, taps;
};

// The size of the filter bank in the request. If it is missing or not allowed,
// this returns no value and makes the response an error.
static optional<Size> getSize(const httplib::Request &request, httplib::Response &response)
{
  const auto channels = parseUnsigned(request.get_param_value("channels"));
  const auto taps = parseUnsigned(request.get_param_value("taps"));

  if (!channels || *channels < MIN_CHANNELS || *channels > MAX_CHANNELS || *channels % 2 != 0
      || !taps || *taps < MIN_TAPS || *taps > MAX_TAPS || *channels * *taps > MAX_COEFFICIENTS) {
    response.status = 400;
    response.set_content("channels must be even and from " + to_string(MIN_CHANNELS) + " to " + to_string(MAX_CHANNELS)
                         + ", taps from " + to_string(MIN_TAPS) + " to " + to_string(MAX_TAPS)
                         + ", and channels * taps at most " + to_string(MAX_COEFFICIENTS) + "\n", "text/plain");
    return nullopt;
  }
  return Size { *channels, *taps };
}


static void handleFilter(const httplib::Request &request, httplib::Response &response)
{
  if (const auto size = getSize(request, response)) {
    response.set_content(filterJSON(size->channels, size->taps), "application/json");
  }
}


// The same for the frequency of the signal.
static optional<double> getFrequency(const httplib::Request &request, httplib::Response &response)
{
  const auto frequency = parseDouble(request.get_param_value("frequency"));
  if (!frequency || abs(*frequency) > 0.5) {
    response.status = 400;
    response.set_content("frequency must be from -0.5 to 0.5\n", "text/plain");
    return nullopt;
  }
  return frequency;
}


static void handleChannelize(const httplib::Request &request, httplib::Response &response)
{
  const auto size = getSize(request, response);
  if (!size) {
    return;
  }
  if (const auto frequency = getFrequency(request, response)) {
    response.set_content(channelizeJSON(size->channels, size->taps, *frequency), "application/json");
  }
}


static void handleReconstruct(const httplib::Request &request, httplib::Response &response)
{
  const auto size = getSize(request, response);
  if (!size) {
    return;
  }
  if (size->channels * size->taps > MAX_RECONSTRUCT_COEFFICIENTS) {
    response.status = 400;
    response.set_content("channels * taps must be at most " + to_string(MAX_RECONSTRUCT_COEFFICIENTS) + "\n", "text/plain");
    return;
  }
  const string names = "," + request.get_param_value("windows") + ",";
  vector<WindowType> windows;
  for (WindowType window : ALL_WINDOWS) {
    if (names.find(string(",") + toString(window) + ",") != string::npos) {
      windows.push_back(window);
    }
  }
  if (const auto frequency = getFrequency(request, response)) {
    response.set_content(reconstructJSON(size->channels, size->taps, *frequency, windows), "application/json");
  }
}


int main(int argc, char *argv[])
{
  const auto port = argc == 1 ? optional<unsigned>(8080) : argc == 2 ? parseUnsigned(argv[1]) : nullopt;
  if (!port || *port < 1 || *port > 65535) {
    fprintf(stderr, "Usage: %s [port]\n", argv[0]);
    return EXIT_FAILURE;
  }

  httplib::Server server;

  // httplib's default lets two servers share a port; we want an error instead.
  server.set_socket_options([](socket_t socket) {
    int yes = 1;
    setsockopt(socket, SOL_SOCKET, SO_REUSEADDR, &yes, sizeof yes);
  });

  // PFB_WEB_ROOT is the directory with the page; the build defines it.
  if (!server.set_mount_point("/", PFB_WEB_ROOT, { { "Cache-Control", "no-cache" } })) {
    fprintf(stderr, "%s: cannot find the web page in %s\n", argv[0], PFB_WEB_ROOT);
    return EXIT_FAILURE;
  }
  server.Get("/api/filter", handleFilter);
  server.Get("/api/channelize", handleChannelize);
  server.Get("/api/reconstruct", handleReconstruct);

  if (!server.bind_to_port("127.0.0.1", *port)) {
    fprintf(stderr, "%s: cannot listen on port %u; is it in use? Try another: %s [port]\n", argv[0], *port, argv[0]);
    return EXIT_FAILURE;
  }
  printf("Open http://localhost:%u/ in a browser. Press Ctrl-C to stop.\n", *port);
  fflush(stdout);
  return server.listen_after_bind() ? EXIT_SUCCESS : EXIT_FAILURE;
}
