#include "siglua/filters.hpp"

#include <algorithm>
#include <array>
#include <numbers>
#include <stdexcept>

namespace siglua {

using std::numbers::pi;

// Lowpass1 -------------------------------------------------------------------
Lowpass1::Lowpass1(double fc, double period, bool high)
    : _tau(1 / (2 * pi * fc)), _high(high) {
  if (!(fc > 0))
    throw std::invalid_argument("lowpass: fc must be positive");
  if (!(period > 0))
    throw std::invalid_argument("lowpass: fs must be positive");
  _clk.period = period;
}

double Lowpass1::push(double x, double t) {
  _clk.tick(t);
  if (std::isnan(_clk.dt))
    _y = x;
  else
    _y += -std::expm1(-std::max(_clk.dt, 0.0) / _tau) * (x - _y);
  return _high ? x - _y : _y;
}

// Sos ------------------------------------------------------------------------
Sos::Sos(std::vector<Biquad> sections)
    : _s(std::move(sections)), _z(2 * _s.size(), 0.0) {
  if (_s.empty())
    throw std::invalid_argument("sos: no sections");
}

double Sos::push(double x, double) {
  if (!_init) { // steady state for a constant input x
    _init = true;
    double u = x;
    for (std::size_t i = 0; i < _s.size(); ++i) {
      const Biquad &q = _s[i];
      const double den = 1 + q.a1 + q.a2;
      if (den == 0) // pole at z = 1: no steady state, start from rest
        break;
      const double y = u * (q.b0 + q.b1 + q.b2) / den;
      _z[2 * i] = y - q.b0 * u;
      _z[2 * i + 1] = q.b2 * u - q.a2 * y;
      u = y;
    }
  }
  for (std::size_t i = 0; i < _s.size(); ++i) {
    const Biquad &q = _s[i];
    double *z = &_z[2 * i];
    const double y = q.b0 * x + z[0];
    z[0] = q.b1 * x - q.a1 * y + z[1];
    z[1] = q.b2 * x - q.a2 * y;
    x = y;
  }
  return x;
}

static cplx sos_response(const std::vector<Biquad> &s, double w) {
  const cplx z1 = std::polar(1.0, -w), z2 = z1 * z1;
  cplx h = 1;
  for (const Biquad &q : s)
    h *= (q.b0 + q.b1 * z1 + q.b2 * z2) / (1.0 + q.a1 * z1 + q.a2 * z2);
  return h;
}

cplx Sos::response(double f, double fs) const {
  return sos_response(_s, 2 * pi * f / fs);
}

// Butterworth ----------------------------------------------------------------
namespace {
using Pair = std::array<cplx, 2>; // second root NaN: first-order section

// Conjugate pairs from the upper half plane, then the real roots two by two,
// pairing the smallest with the largest (bandpass: a zero at -1 with one at +1).
std::vector<Pair> pair_roots(const std::vector<cplx> &r) {
  std::vector<Pair> out;
  std::vector<double> re;
  for (const cplx &v : r) {
    if (std::fabs(v.imag()) <= 1e-9 * std::max(1.0, std::abs(v)))
      re.push_back(v.real());
    else if (v.imag() > 0)
      out.push_back({v, std::conj(v)});
  }
  std::sort(re.begin(), re.end());
  std::size_t i = 0, j = re.size();
  while (j - i >= 2)
    out.push_back({re[i++], re[--j]});
  if (i < j)
    out.push_back({re[i], cplx(NAN, 0)});
  return out;
}
} // namespace

std::vector<Biquad> butter(int order, Band band, double f1, double fs,
                           double f2) {
  if (order < 1 || order > 16)
    throw std::invalid_argument("butter: order must be 1..16");
  if (!(fs > 0) || !(f1 > 0 && f1 < fs / 2))
    throw std::invalid_argument("butter: need 0 < fc < fs/2");
  const bool two = band == Band::bandpass || band == Band::bandstop;
  if (two && !(f2 > f1 && f2 < fs / 2))
    throw std::invalid_argument("butter: need 0 < f1 < f2 < fs/2");

  // analog prototype poles, then frequency transformation (prewarped)
  const double fs2 = 2 * fs, w1 = fs2 * std::tan(pi * f1 / fs),
               w2 = two ? fs2 * std::tan(pi * f2 / fs) : 0,
               bw = w2 - w1, w0 = std::sqrt(w1 * w2);
  std::vector<cplx> p, z;
  for (int k = 0; k < order; ++k) {
    const cplx pk = std::polar(1.0, pi * (2 * k + order + 1) / (2.0 * order));
    switch (band) {
    case Band::lowpass: p.push_back(pk * w1); break;
    case Band::highpass:
      p.push_back(w1 / pk);
      z.push_back(0);
      break;
    case Band::bandpass: {
      const cplx pl = pk * bw / 2.0, r = std::sqrt(pl * pl - w0 * w0);
      p.push_back(pl + r);
      p.push_back(pl - r);
      z.push_back(0);
      break;
    }
    case Band::bandstop: {
      const cplx ph = bw / 2.0 / pk, r = std::sqrt(ph * ph - w0 * w0);
      p.push_back(ph + r);
      p.push_back(ph - r);
      z.push_back({0, w0});
      z.push_back({0, -w0});
      break;
    }
    }
  }
  // bilinear transform; zeros at infinity go to z = -1
  for (cplx &v : p)
    v = (fs2 + v) / (fs2 - v);
  for (cplx &v : z)
    v = (fs2 + v) / (fs2 - v);
  while (z.size() < p.size())
    z.push_back(-1);

  const auto pp = pair_roots(p), zz = pair_roots(z);
  if (pp.size() != zz.size())
    throw std::logic_error("butter: pole/zero pairing failed");
  std::vector<Biquad> s;
  for (std::size_t i = 0; i < pp.size(); ++i) {
    const auto coeffs = [](const Pair &r) { // (1 - r0 z^-1)(1 - r1 z^-1)
      if (std::isnan(r[1].real()))
        return std::array<double, 3>{1, -r[0].real(), 0};
      return std::array<double, 3>{1, -(r[0] + r[1]).real(),
                                   (r[0] * r[1]).real()};
    };
    const auto b = coeffs(zz[i]), a = coeffs(pp[i]);
    s.push_back({b[0], b[1], b[2], a[1], a[2]});
  }
  // unit gain at the reference frequency
  const double wref = band == Band::highpass   ? pi
                      : band == Band::bandpass ? 2 * std::atan(w0 / fs2)
                                               : 0;
  const double g = std::abs(sos_response(s, wref));
  s[0].b0 /= g, s[0].b1 /= g, s[0].b2 /= g;
  return s;
}

Biquad notch(double f0, double q, double fs) {
  if (!(fs > 0) || !(f0 > 0 && f0 < fs / 2) || !(q > 0))
    throw std::invalid_argument("notch: need 0 < f0 < fs/2 and q > 0");
  const double w = 2 * pi * f0 / fs, c = std::cos(w),
               alpha = std::sin(w) / (2 * q), a0 = 1 + alpha;
  return {1 / a0, -2 * c / a0, 1 / a0, -2 * c / a0, (1 - alpha) / a0};
}

// Fir ------------------------------------------------------------------------
Fir::Fir(std::vector<double> taps) : _h(std::move(taps)), _x(2 * _h.size()) {
  if (_h.empty())
    throw std::invalid_argument("fir: no taps");
}

double Fir::push(double x, double) {
  const std::size_t n = _h.size();
  if (!_init) {
    _init = true;
    std::fill(_x.begin(), _x.end(), x);
  }
  _pos = (_pos == 0 ? n : _pos) - 1;
  _x[_pos] = _x[_pos + n] = x;
  const double *w = &_x[_pos]; // w[k] = x[-k]
  double y = 0;
  for (std::size_t k = 0; k < n; ++k)
    y += _h[k] * w[k];
  return y;
}

std::vector<double> fir_design(Band band, std::size_t n, double f1, double fs,
                               double f2, Window win, double beta) {
  if (n < 1)
    throw std::invalid_argument("fir_design: n must be >= 1");
  if (!(fs > 0) || !(f1 > 0 && f1 < fs / 2))
    throw std::invalid_argument("fir_design: need 0 < fc < fs/2");
  const bool two = band == Band::bandpass || band == Band::bandstop;
  if (two && !(f2 > f1 && f2 < fs / 2))
    throw std::invalid_argument("fir_design: need 0 < f1 < f2 < fs/2");
  if ((band == Band::highpass || band == Band::bandstop) && n % 2 == 0)
    throw std::invalid_argument("fir_design: highpass and bandstop need odd n");

  const auto w = window(win, n, false, beta);
  const double mid = double(n - 1) / 2;
  const auto lp = [&](double fc) {
    std::vector<double> h(n);
    const double c = 2 * fc / fs;
    for (std::size_t i = 0; i < n; ++i) {
      const double x = c * (double(i) - mid);
      h[i] = c * (x == 0 ? 1 : std::sin(pi * x) / (pi * x)) * w[i];
    }
    return h;
  };
  const auto gain = [&](const std::vector<double> &h, double f) {
    cplx g = 0;
    for (std::size_t i = 0; i < n; ++i)
      g += h[i] * std::polar(1.0, -2 * pi * f / fs * double(i));
    return std::abs(g);
  };
  std::vector<double> h = lp(f1);
  if (two) {
    const auto h2 = lp(f2);
    for (std::size_t i = 0; i < n; ++i)
      h[i] = h2[i] - h[i];
  }
  const double g = two ? gain(h, (f1 + f2) / 2) : gain(h, 0);
  for (double &v : h)
    v /= g;
  if (band == Band::highpass || band == Band::bandstop) { // spectral inversion
    for (double &v : h)
      v = -v;
    h[n / 2] += 1;
  }
  return h;
}

// Savitzky-Golay -------------------------------------------------------------
std::vector<double> savgol(std::size_t n, int order, int deriv, double dt,
                           bool at_end) {
  if (order < 0 || deriv < 0 || deriv > order || std::size_t(order) >= n)
    throw std::invalid_argument("savgol: need 0 <= deriv <= order < n");
  if (!(dt > 0))
    throw std::invalid_argument("savgol: fs must be positive");
  const int m = order + 1;
  const double pos = at_end ? double(n - 1) : double(n - 1) / 2;
  // normal equations (A^T A) y = e_deriv, A[j][p] = z_j^p, z_j = j - pos
  std::vector<double> M(std::size_t(m * (m + 1)), 0.0);
  for (std::size_t j = 0; j < n; ++j) {
    const double z = double(j) - pos;
    for (int r = 0; r < m; ++r)
      for (int c = 0; c < m; ++c)
        M[std::size_t(r * (m + 1) + c)] += std::pow(z, r + c);
  }
  M[std::size_t(deriv * (m + 1) + m)] = 1;
  for (int c = 0; c < m; ++c) { // Gauss-Jordan with partial pivoting
    int piv = c;
    for (int r = c + 1; r < m; ++r)
      if (std::fabs(M[std::size_t(r * (m + 1) + c)]) >
          std::fabs(M[std::size_t(piv * (m + 1) + c)]))
        piv = r;
    for (int k = 0; k <= m; ++k)
      std::swap(M[std::size_t(c * (m + 1) + k)], M[std::size_t(piv * (m + 1) + k)]);
    for (int r = 0; r < m; ++r) {
      if (r == c)
        continue;
      const double f = M[std::size_t(r * (m + 1) + c)] / M[std::size_t(c * (m + 1) + c)];
      for (int k = c; k <= m; ++k)
        M[std::size_t(r * (m + 1) + k)] -= f * M[std::size_t(c * (m + 1) + k)];
    }
  }
  double fact = 1;
  for (int k = 2; k <= deriv; ++k)
    fact *= k;
  const double scale = fact / std::pow(dt, deriv);
  std::vector<double> h(n);
  for (std::size_t j = 0; j < n; ++j) {
    const double z = double(j) - pos;
    double c = 0;
    for (int p = 0; p < m; ++p)
      c += M[std::size_t(p * (m + 1) + m)] / M[std::size_t(p * (m + 1) + p)] *
           std::pow(z, p);
    h[n - 1 - j] = c * scale; // taps[0] is the newest sample
  }
  return h;
}

// Median, Hampel -------------------------------------------------------------
Median::Median(std::size_t n) : _w(n) {
  if (n < 1)
    throw std::invalid_argument("median: n must be >= 1");
}

Hampel::Hampel(std::size_t n, double k) : _w(n), _k(k) {
  if (n < 1 || !(k > 0))
    throw std::invalid_argument("hampel: need n >= 1 and k > 0");
  _dev.reserve(n);
}

double Hampel::push(double x, double) {
  _w.push(x);
  const double med = _w.median();
  _dev.clear();
  for (double v : _w.sorted())
    _dev.push_back(std::fabs(v - med));
  const auto mid = _dev.begin() + std::ptrdiff_t(_dev.size() / 2);
  std::nth_element(_dev.begin(), mid, _dev.end());
  double mad = *mid;
  if (_dev.size() % 2 == 0)
    mad = (mad + *std::max_element(_dev.begin(), mid)) / 2;
  if (std::fabs(x - med) > _k * 1.4826 * mad) {
    ++_count;
    return med;
  }
  return x;
}

// Deriv, Integ ---------------------------------------------------------------
double Deriv::push(double x, double t) {
  _clk.tick(t);
  if (!std::isnan(_xp) && _clk.dt > 0)
    _y = (x - _xp) / _clk.dt;
  _xp = x;
  return _y;
}

double Integ::push(double x, double t) {
  _clk.tick(t);
  if (!std::isnan(_xp) && _clk.dt > 0)
    _y += 0.5 * (x + _xp) * _clk.dt;
  _xp = x;
  return _y;
}

Lms::Lms(std::size_t n, double mu, bool normalized, double eps)
    : _w(n, 0.0), _mu(mu), _eps(eps), _norm(normalized) {
  if (n == 0) throw std::invalid_argument("lms: n must be >= 1");
  if (!(mu > 0) || (normalized && !(mu < 2)))
    throw std::invalid_argument(normalized ? "lms: need 0 < mu < 2" : "lms: need mu > 0");
}

double Lms::push(const double *phi, double y) {
  double yh = 0, pp = 0;
  for (std::size_t i = 0; i < _w.size(); ++i) yh += _w[i] * phi[i], pp += phi[i] * phi[i];
  _e = y - yh;
  const double g = _norm ? _mu * _e / (_eps + pp) : _mu * _e;
  for (std::size_t i = 0; i < _w.size(); ++i) _w[i] += g * phi[i];
  return yh;
}

void Lms::reset() {
  std::fill(_w.begin(), _w.end(), 0.0);
  _e = NAN;
}

} // namespace siglua
