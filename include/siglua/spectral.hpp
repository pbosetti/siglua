#pragma once
// Spectral analysis: FFT of any length, windows, streaming STFT/Welch, Goertzel.

#include <cmath>
#include <complex>
#include <cstddef>
#include <utility>
#include <vector>

namespace siglua {

using cplx = std::complex<double>;

enum class Window { rect, hann, hamming, blackman, flattop, kaiser };

/// Window of `n` points: periodic (DFT-even, for spectra) or symmetric (for
/// FIR design). `beta` is the Kaiser shape (0: rect, larger: wider main lobe,
/// lower side lobes); other kinds ignore it.
std::vector<double> window(Window kind, std::size_t n, bool periodic = true,
                           double beta = 8.6);

/// FFT plan for length n: radix-2 for powers of two, Bluestein otherwise.
/// Holds its own scratch, so one plan must not run on two threads at once.
class Fft {
public:
  explicit Fft(std::size_t n);
  /// In place, n values. Forward is unscaled; inverse is scaled by 1/n.
  void operator()(cplx *a, bool inverse = false);
  std::size_t size() const { return _n; }

private:
  void radix2(cplx *a) const;
  std::size_t _n, _m;
  std::vector<cplx> _tw, _chirp, _bfft, _buf;
};

/// Streaming short-time spectrum of one channel: frames of `n` samples every
/// `hop` samples, windowed. Single-sided, n/2 + 1 bins at f_k = k fs / n.
/// Amplitude mode: a sine of amplitude A reads A (window coherent gain
/// corrected). PSD mode (Welch): one-sided density in units^2/Hz, averaged
/// over frames, cumulatively (alpha NaN) or exponentially with weight alpha.
class Spectrum {
public:
  Spectrum(std::size_t n, std::size_t hop, Window w, double fs, bool psd,
           double alpha = NAN, double beta = 8.6);
  /// True when this sample completed a frame and value() was updated.
  bool push(double x);
  std::size_t bins() const { return _val.size(); }
  double freq(std::size_t k) const { return double(k) * _fs / double(_n); }
  const std::vector<double> &value() const { return _val; }
  std::size_t frames() const { return _frames; }

private:
  std::size_t _n, _hop, _head = 0, _count = 0, _frames = 0;
  double _fs, _alpha, _sw, _sw2;
  bool _psd;
  Fft _fft;
  std::vector<double> _buf, _w, _val;
  std::vector<cplx> _work;
};

/// Goertzel single-tone detector at `f` Hz over blocks of `n` samples. push
/// returns the amplitude of the last complete block (NaN before the first).
/// phase() is that of a cosine starting at the block's first sample.
class Goertzel {
public:
  Goertzel(double f, std::size_t n, double fs);
  double push(double x, double = NAN);
  double amp() const { return _amp; }
  double phase() const { return _phase; }

private:
  double _w, _coeff, _s1 = 0, _s2 = 0, _amp = NAN, _phase = NAN;
  std::size_t _n, _i = 0;
};

/// Dominant frequency of a spectrum (bins f, amplitudes a), DC bin excluded,
/// refined by parabolic interpolation when the bin is a local maximum.
/// Returns {frequency, amplitude}.
std::pair<double, double> peakfreq(const double *f, const double *a, std::size_t n);

/// Sample autocorrelation of n samples for lags 0..maxlag (maxlag < n): the
/// biased estimator r_k = c_k / c_0, c_k = (1/n) sum_t (x_t - m)(x_{t+k} - m),
/// by FFT zero-padded to avoid wrap-around (O(n log n)). Keeps its plan and
/// buffers between calls.
class Acf {
public:
  Acf(std::size_t n, std::size_t maxlag);
  /// Writes r[0..maxlag]; false (r untouched) for a constant signal.
  bool operator()(const double *x, double *r);
  std::size_t size() const { return _n; }
  std::size_t maxlag() const { return _maxlag; }

private:
  std::size_t _n, _maxlag;
  Fft _fft;
  std::vector<cplx> _w;
};

/// Partial autocorrelation phi_kk, k = 0..maxlag (phi_00 = 1), from the
/// autocorrelation r[0..maxlag] by the Durbin-Levinson recursion. `work`
/// holds 2 * (maxlag + 1) doubles. Lags after a singular step are NaN.
void pacf(const double *r, std::size_t maxlag, double *phi, double *work);

/// Streaming autocorrelation of one channel: ACF and PACF for lags 0..maxlag
/// of the last n samples, every hop samples (both NaN for a constant window).
class Autocorr {
public:
  Autocorr(std::size_t n, std::size_t maxlag, std::size_t hop);
  bool push(double x); ///< true when this sample completed a frame
  const std::vector<double> &acf() const { return _r; }
  const std::vector<double> &pacf() const { return _p; }
  std::size_t frames() const { return _frames; }

private:
  std::size_t _n, _hop, _head = 0, _count = 0, _frames = 0;
  Acf _acf;
  std::vector<double> _buf, _frame, _r, _p, _work;
};

} // namespace siglua
