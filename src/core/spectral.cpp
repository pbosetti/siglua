#include "siglua/spectral.hpp"

#include <algorithm>
#include <numbers>
#include <stdexcept>

namespace siglua {

using std::numbers::pi;

// std::complex operator* checks for inf/NaN (a library call): not in the loops.
static inline cplx mul(cplx a, cplx b) {
  return {a.real() * b.real() - a.imag() * b.imag(),
          a.real() * b.imag() + a.imag() * b.real()};
}

// Modified Bessel function of the first kind, order 0 (power series).
static double bessel_i0(double x) {
  double sum = 1, term = 1;
  for (int k = 1; term > 1e-17 * sum; ++k) {
    const double r = x / (2 * k);
    term *= r * r;
    sum += term;
  }
  return sum;
}

std::vector<double> window(Window kind, std::size_t n, bool periodic,
                           double beta) {
  if (kind == Window::kaiser && !(beta >= 0))
    throw std::invalid_argument("window: kaiser beta must be >= 0");
  std::vector<double> w(n, 1.0);
  if (n < 2 || kind == Window::rect)
    return w;
  const double N = double(periodic ? n : n - 1);
  const double i0b = kind == Window::kaiser ? bessel_i0(beta) : 1;
  for (std::size_t i = 0; i < n; ++i) {
    const double x = 2 * pi * double(i) / N;
    switch (kind) {
    case Window::hann: w[i] = 0.5 - 0.5 * std::cos(x); break;
    case Window::hamming: w[i] = 0.54 - 0.46 * std::cos(x); break;
    case Window::blackman:
      w[i] = 0.42 - 0.5 * std::cos(x) + 0.08 * std::cos(2 * x);
      break;
    case Window::flattop:
      w[i] = 0.21557895 - 0.41663158 * std::cos(x) +
             0.277263158 * std::cos(2 * x) - 0.083578947 * std::cos(3 * x) +
             0.006947368 * std::cos(4 * x);
      break;
    case Window::kaiser: {
      const double r = 2 * double(i) / N - 1;
      w[i] = bessel_i0(beta * std::sqrt(std::max(0.0, 1 - r * r))) / i0b;
      break;
    }
    case Window::rect: break;
    }
  }
  return w;
}

// Fft ------------------------------------------------------------------------
Fft::Fft(std::size_t n) : _n(n), _m(1) {
  if (n < 1)
    throw std::invalid_argument("fft: length must be >= 1");
  const bool pow2 = (n & (n - 1)) == 0;
  while (_m < (pow2 ? n : 2 * n - 1))
    _m <<= 1;
  _tw.resize(_m / 2);
  for (std::size_t k = 0; k < _m / 2; ++k)
    _tw[k] = std::polar(1.0, -2 * pi * double(k) / double(_m));
  if (pow2)
    return;
  // Bluestein: X_k = w_k sum_j (x_j w_j) conj(w_{k-j}), w_k = exp(-i pi k^2 / n)
  _chirp.resize(n);
  for (std::size_t k = 0; k < n; ++k) // k^2 mod 2n keeps the angle exact
    _chirp[k] = std::polar(1.0, -pi * double((k * k) % (2 * n)) / double(n));
  _bfft.assign(_m, cplx{});
  _bfft[0] = std::conj(_chirp[0]);
  for (std::size_t k = 1; k < n; ++k)
    _bfft[k] = _bfft[_m - k] = std::conj(_chirp[k]);
  radix2(_bfft.data());
  _buf.resize(_m);
}

void Fft::radix2(cplx *a) const {
  const std::size_t m = _m;
  for (std::size_t i = 1, j = 0; i < m; ++i) {
    std::size_t bit = m >> 1;
    for (; j & bit; bit >>= 1)
      j ^= bit;
    j ^= bit;
    if (i < j)
      std::swap(a[i], a[j]);
  }
  for (std::size_t len = 2; len <= m; len <<= 1) {
    const std::size_t half = len / 2, step = m / len;
    for (std::size_t i = 0; i < m; i += len)
      for (std::size_t k = 0; k < half; ++k) {
        const cplx u = a[i + k], v = mul(a[i + k + half], _tw[k * step]);
        a[i + k] = u + v;
        a[i + k + half] = u - v;
      }
  }
}

void Fft::operator()(cplx *a, bool inverse) {
  if (inverse) // ifft(x) = conj(fft(conj(x))) / n
    for (std::size_t i = 0; i < _n; ++i)
      a[i] = std::conj(a[i]);
  if (_chirp.empty()) {
    radix2(a);
  } else {
    for (std::size_t k = 0; k < _n; ++k)
      _buf[k] = mul(a[k], _chirp[k]);
    std::fill(_buf.begin() + std::ptrdiff_t(_n), _buf.end(), cplx{});
    radix2(_buf.data());
    for (std::size_t k = 0; k < _m; ++k) // inverse radix-2 by conjugation
      _buf[k] = std::conj(mul(_buf[k], _bfft[k]));
    radix2(_buf.data());
    const double s = 1.0 / double(_m);
    for (std::size_t k = 0; k < _n; ++k)
      a[k] = mul(std::conj(_buf[k]) * s, _chirp[k]);
  }
  if (inverse) {
    const double s = 1.0 / double(_n);
    for (std::size_t i = 0; i < _n; ++i)
      a[i] = std::conj(a[i]) * s;
  }
}

// Spectrum -------------------------------------------------------------------
Spectrum::Spectrum(std::size_t n, std::size_t hop, Window w, double fs,
                   bool psd, double alpha, double beta)
    : _n(n), _hop(hop), _fs(fs), _alpha(alpha), _psd(psd), _fft(n ? n : 1) {
  if (n < 2)
    throw std::invalid_argument("spectrum: n must be >= 2");
  if (hop < 1)
    throw std::invalid_argument("spectrum: hop must be >= 1");
  if (!(fs > 0))
    throw std::invalid_argument("spectrum: fs must be positive");
  if (!std::isnan(alpha) && !(alpha > 0 && alpha <= 1))
    throw std::invalid_argument("spectrum: alpha must be in (0, 1]");
  _w = window(w, n, true, beta);
  _sw = _sw2 = 0;
  for (double v : _w)
    _sw += v, _sw2 += v * v;
  _buf.assign(n, 0.0);
  _work.resize(n);
  _val.assign(n / 2 + 1, 0.0);
}

bool Spectrum::push(double x) {
  _buf[_head] = x;
  _head = (_head + 1) % _n;
  if (++_count < _n || (_count - _n) % _hop)
    return false;
  for (std::size_t i = 0; i < _n; ++i) // oldest first
    _work[i] = _buf[(_head + i) % _n] * _w[i];
  _fft(_work.data());
  ++_frames;
  for (std::size_t k = 0; k < _val.size(); ++k) {
    const bool edge = k == 0 || 2 * k == _n; // DC and Nyquist are not doubled
    const double m2 = std::norm(_work[k]);
    if (!_psd) {
      _val[k] = std::sqrt(m2) / _sw * (edge ? 1 : 2);
    } else {
      const double p = m2 / (_fs * _sw2) * (edge ? 1 : 2);
      const double a = std::isnan(_alpha) ? 1.0 / double(_frames) : _alpha;
      _val[k] = _frames == 1 ? p : _val[k] + a * (p - _val[k]);
    }
  }
  return true;
}

// Goertzel -------------------------------------------------------------------
Goertzel::Goertzel(double f, std::size_t n, double fs) : _n(n) {
  if (n < 1 || !(fs > 0) || !(f >= 0 && f <= fs / 2))
    throw std::invalid_argument("goertzel: need n >= 1, fs > 0, 0 <= f <= fs/2");
  _w = 2 * pi * f / fs;
  _coeff = 2 * std::cos(_w);
}

double Goertzel::push(double x, double) {
  const double s0 = x + _coeff * _s1 - _s2;
  _s2 = _s1;
  _s1 = s0;
  if (++_i == _n) {
    // y = s1 - e^{-jw} s2 = e^{jw(n-1)} X(w)
    const cplx y{_s1 - _s2 * std::cos(_w), _s2 * std::sin(_w)};
    const cplx X = y * std::polar(1.0, -_w * double(_n - 1));
    const bool edge = _w == 0 || std::fabs(_w - pi) < 1e-12;
    _amp = std::abs(X) / double(_n) * (edge ? 1 : 2);
    _phase = std::arg(X);
    _s1 = _s2 = 0;
    _i = 0;
  }
  return _amp;
}

// peakfreq -------------------------------------------------------------------
std::pair<double, double> peakfreq(const double *f, const double *a,
                                   std::size_t n) {
  if (n == 0)
    return {NAN, NAN};
  if (n == 1)
    return {f[0], a[0]};
  std::size_t k = 1;
  for (std::size_t i = 2; i < n; ++i)
    if (a[i] > a[k])
      k = i;
  if (k + 1 >= n)
    return {f[k], a[k]};
  const double l = a[k - 1], c = a[k], r = a[k + 1], den = l - 2 * c + r;
  if (l > c || r > c || den == 0) // not a local maximum (e.g. a big DC bin)
    return {f[k], c};
  const double d = 0.5 * (l - r) / den;
  return {f[k] + d * (f[k + 1] - f[k]), c - 0.25 * (l - r) * d};
}

// Acf, pacf, Autocorr ---------------------------------------------------------
static std::size_t acf_pad(std::size_t n) { // radix-2 size >= 2n - 1: no wrap-around
  std::size_t m = 1;
  while (m < 2 * n - 1)
    m <<= 1;
  return m;
}

Acf::Acf(std::size_t n, std::size_t maxlag)
    : _n(n), _maxlag(maxlag), _fft(acf_pad(n < 2 ? 2 : n)) {
  if (n < 2)
    throw std::invalid_argument("acf: need at least 2 samples");
  if (maxlag >= n)
    throw std::invalid_argument("acf: maxlag must be < n");
  _w.resize(_fft.size());
}

bool Acf::operator()(const double *x, double *r) {
  double m = 0;
  for (std::size_t i = 0; i < _n; ++i)
    m += x[i];
  m /= double(_n);
  for (std::size_t i = 0; i < _n; ++i)
    _w[i] = x[i] - m;
  std::fill(_w.begin() + std::ptrdiff_t(_n), _w.end(), cplx{});
  _fft(_w.data()); // Wiener-Khinchin: autocovariance = ifft(|X|^2)
  for (cplx &v : _w)
    v = std::norm(v);
  _fft(_w.data(), true);
  const double c0 = _w[0].real();
  if (!(c0 > 0))
    return false;
  for (std::size_t k = 0; k <= _maxlag; ++k)
    r[k] = _w[k].real() / c0;
  return true;
}

void pacf(const double *r, std::size_t maxlag, double *phi, double *work) {
  double *a = work, *b = work + maxlag + 1; // AR coefficients of order k-1, k
  double v = 1;                             // normalised prediction error
  phi[0] = 1;
  for (std::size_t k = 1; k <= maxlag; ++k) {
    if (!(v > 1e-14)) { // perfectly predictable: higher lags undefined
      for (; k <= maxlag; ++k)
        phi[k] = NAN;
      return;
    }
    double num = r[k];
    for (std::size_t j = 1; j < k; ++j)
      num -= a[j] * r[k - j];
    const double kk = num / v;
    for (std::size_t j = 1; j < k; ++j)
      b[j] = a[j] - kk * a[k - j];
    b[k] = kk;
    v *= 1 - kk * kk;
    phi[k] = kk;
    std::swap(a, b);
  }
}

Autocorr::Autocorr(std::size_t n, std::size_t maxlag, std::size_t hop)
    : _n(n), _hop(hop), _acf(n, maxlag) {
  if (hop < 1)
    throw std::invalid_argument("autocorr: hop must be >= 1");
  _buf.assign(n, 0.0);
  _frame.assign(n, 0.0);
  _r.assign(maxlag + 1, NAN);
  _p.assign(maxlag + 1, NAN);
  _work.assign(2 * (maxlag + 1), 0.0);
}

bool Autocorr::push(double x) {
  _buf[_head] = x;
  _head = (_head + 1) % _n;
  if (++_count < _n || (_count - _n) % _hop)
    return false;
  for (std::size_t i = 0; i < _n; ++i) // oldest first
    _frame[i] = _buf[(_head + i) % _n];
  ++_frames;
  if (_acf(_frame.data(), _r.data())) {
    siglua::pacf(_r.data(), _r.size() - 1, _p.data(), _work.data());
  } else {
    std::fill(_r.begin(), _r.end(), NAN);
    std::fill(_p.begin(), _p.end(), NAN);
  }
  return true;
}

} // namespace siglua
