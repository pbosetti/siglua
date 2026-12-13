#pragma once
// Spectral analysis: FFT of any length, windows, streaming STFT/Welch, Goertzel.

#include <cmath>
#include <complex>
#include <cstddef>
#include <utility>
#include <vector>

namespace siglua {

using cplx = std::complex<double>;

enum class Window { rect, hann, hamming, blackman, flattop };

/// Window of `n` points: periodic (DFT-even, for spectra) or symmetric (for
/// FIR design).
std::vector<double> window(Window kind, std::size_t n, bool periodic = true);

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
           double alpha = NAN);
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

} // namespace siglua
