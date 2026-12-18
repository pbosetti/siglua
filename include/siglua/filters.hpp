#pragma once
// Digital filters. Each class handles one channel; push(x, t) returns the
// filtered sample. Constructors and designers throw std::invalid_argument on
// bad parameters.

#include "siglua/ring.hpp"
#include "siglua/spectral.hpp"
#include "siglua/time.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace siglua {

enum class Band { lowpass, highpass, bandpass, bandstop };

/// First-order low-pass (or, with `high`, high-pass = x - lowpass) with cutoff
/// `fc` (Hz), exact for irregular sample times: a = 1 - exp(-dt / tau),
/// tau = 1 / (2 pi fc). `period` is dt when no time is given. The first sample
/// initialises the state (no start-up transient).
class Lowpass1 {
public:
  Lowpass1(double fc, double period = 1, bool high = false);
  double push(double x, double t = NAN);

private:
  double _tau, _y = 0;
  bool _high;
  Clock _clk;
};

/// One second-order section, a0 = 1:
/// y = b0 x + b1 x[-1] + b2 x[-2] - a1 y[-1] - a2 y[-2].
struct Biquad {
  double b0, b1, b2, a1, a2;
};

/// Cascade of biquads (transposed direct form II). The first sample sets the
/// steady state for a constant input, so a DC offset gives no transient.
class Sos {
public:
  explicit Sos(std::vector<Biquad> sections);
  double push(double x, double = NAN);
  const std::vector<Biquad> &sections() const { return _s; }
  /// Complex gain at frequency `f` for sample rate `fs`.
  cplx response(double f, double fs) const;

private:
  std::vector<Biquad> _s;
  std::vector<double> _z;
  bool _init = false;
};

/// Butterworth design (bilinear transform with prewarping) as biquads.
/// `order` 1..16; f1 is the cutoff, or the lower edge for band filters with
/// f2 the upper; 0 < f1 < f2 < fs/2. Gain 1 at DC (lp, bs), Nyquist (hp) or
/// the band centre (bp). A band filter has 2*order poles.
std::vector<Biquad> butter(int order, Band band, double f1, double fs,
                           double f2 = 0);
/// Notch (RBJ cookbook) at `f0` Hz with quality factor `q`.
Biquad notch(double f0, double q, double fs);

/// FIR filter; taps[0] multiplies the newest sample. The first sample fills
/// the history (no start-up transient).
class Fir {
public:
  explicit Fir(std::vector<double> taps);
  double push(double x, double = NAN);
  const std::vector<double> &taps() const { return _h; }

private:
  std::vector<double> _h, _x; // _x is doubled: the window is always contiguous
  std::size_t _pos = 0;
  bool _init = false;
};

/// Windowed-sinc FIR design, `n` taps (odd for highpass and bandstop), unit
/// gain in the pass band (DC, Nyquist or band centre). Window is symmetric.
std::vector<double> fir_design(Band band, std::size_t n, double f1, double fs,
                               double f2 = 0, Window w = Window::hamming,
                               double beta = 8.6);

/// Savitzky-Golay FIR taps (taps[0] for the newest sample) for a window of `n`
/// samples, polynomial `order`, derivative `deriv` (0 = smoothing), sample
/// period `dt`, evaluated at the window centre (delay (n-1)/2 samples) or, with
/// `at_end`, at the newest sample (no delay, noisier).
std::vector<double> savgol(std::size_t n, int order, int deriv = 0,
                           double dt = 1, bool at_end = false);

/// Running median of the last `n` samples.
class Median {
public:
  explicit Median(std::size_t n);
  double push(double x, double = NAN) {
    _w.push(x);
    return _w.median();
  }

private:
  SortedWindow _w;
};

/// Hampel filter: outputs the window median when the sample is farther than
/// k * 1.4826 * MAD from it, else the sample itself. Causal (window ends at
/// the current sample).
class Hampel {
public:
  Hampel(std::size_t n, double k = 3);
  double push(double x, double = NAN);
  double outliers() const { return double(_count); } ///< samples replaced

private:
  SortedWindow _w;
  double _k;
  std::vector<double> _dev;
  std::size_t _count = 0;
};

/// Time derivative (x - x[-1]) / dt; 0 until the second sample, held when dt <= 0.
class Deriv {
public:
  explicit Deriv(double period = 1) { _clk.period = period; }
  double push(double x, double t = NAN);

private:
  Clock _clk;
  double _xp = NAN, _y = 0;
};

/// Time integral by the trapezoidal rule, from 0 at the first sample.
class Integ {
public:
  explicit Integ(double period = 1) { _clk.period = period; }
  double push(double x, double t = NAN);

private:
  Clock _clk;
  double _xp = NAN, _y = 0;
};

/// (Normalised) least-mean-squares adaptive linear filter: predicts y as
/// w . phi, then w += mu e phi / (eps + phi . phi) (normalised) or mu e phi.
class Lms {
public:
  Lms(std::size_t n, double mu = 0.5, bool normalized = true, double eps = 1e-9);
  /// A-priori prediction w . phi (phi: n values), then the weight update.
  double push(const double *phi, double y);
  const std::vector<double> &weights() const { return _w; }
  double error() const { return _e; } ///< a-priori error of the last push
  void reset();

private:
  std::vector<double> _w;
  double _mu, _eps, _e = NAN;
  bool _norm;
};

} // namespace siglua
