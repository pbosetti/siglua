#include "siglua/stats.hpp"

#include <algorithm>
#include <stdexcept>

namespace siglua {

// Continued fraction for the incomplete beta (modified Lentz).
static double betacf(double a, double b, double x) {
  constexpr double eps = 1e-15, tiny = 1e-300;
  const double qab = a + b, qap = a + 1, qam = a - 1;
  double c = 1, d = 1 - qab * x / qap;
  d = 1 / (std::fabs(d) < tiny ? tiny : d);
  double h = d;
  for (int m = 1; m <= 300; ++m) {
    const int m2 = 2 * m;
    double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d;
    d = 1 / (std::fabs(d) < tiny ? tiny : d);
    c = 1 + aa / c;
    c = std::fabs(c) < tiny ? tiny : c;
    h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1 + aa * d;
    d = 1 / (std::fabs(d) < tiny ? tiny : d);
    c = 1 + aa / c;
    c = std::fabs(c) < tiny ? tiny : c;
    const double del = d * c;
    h *= del;
    if (std::fabs(del - 1) < eps)
      break;
  }
  return h;
}

double betai(double a, double b, double x) {
  if (x <= 0)
    return 0;
  if (x >= 1)
    return 1;
  const double bt = std::exp(std::lgamma(a + b) - std::lgamma(a) -
                             std::lgamma(b) + a * std::log(x) +
                             b * std::log1p(-x));
  return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a
                                   : 1 - bt * betacf(b, a, 1 - x) / b;
}

double student_t_p2(double t, double df) {
  if (std::isinf(t))
    return 0;
  return betai(df / 2, 0.5, df / (df + t * t));
}

// Stats ----------------------------------------------------------------------
double Stats::push(double x, double) {
  const double n1 = _n++, n = _n;
  const double d = x - _mean, dn = d / n, dn2 = dn * dn, term1 = d * dn * n1;
  _mean += dn;
  _m4 += term1 * dn2 * (n * n - 3 * n + 3) + 6 * dn2 * _m2 - 4 * dn * _m3;
  _m3 += term1 * dn * (n - 2) - 3 * dn * _m2;
  _m2 += term1;
  _min = std::min(_min, x);
  _max = std::max(_max, x);
  return _mean;
}

double Stats::skew() const {
  return _n > 2 && _m2 > 0 ? std::sqrt(_n) * _m3 / std::pow(_m2, 1.5) : NAN;
}

double Stats::kurt() const {
  return _n > 3 && _m2 > 0 ? _n * _m4 / (_m2 * _m2) - 3 : NAN;
}

// Ewma -----------------------------------------------------------------------
Ewma::Ewma(double alpha, double tau, double period) : _alpha(alpha), _tau(tau) {
  if (std::isnan(tau) && !(alpha > 0 && alpha <= 1))
    throw std::invalid_argument("ewma: alpha must be in (0, 1]");
  if (!std::isnan(tau) && !(tau > 0))
    throw std::invalid_argument("ewma: tau must be positive");
  if (!(period > 0))
    throw std::invalid_argument("ewma: fs must be positive");
  _clk.period = period;
}

double Ewma::push(double x, double t) {
  _clk.tick(t);
  if (_n++ == 0) {
    _mean = x;
    _var = 0;
    return x;
  }
  const double a =
      std::isnan(_tau) ? _alpha : -std::expm1(-std::max(_clk.dt, 0.0) / _tau);
  const double d = x - _mean, inc = a * d;
  _mean += inc;
  _var = (1 - a) * (_var + d * inc);
  return _mean;
}

// MStats ---------------------------------------------------------------------
MStats::MStats(std::size_t n) : _w(n) {
  if (n < 1)
    throw std::invalid_argument("mstats: n must be >= 1");
}

double MStats::push(double x, double) {
  const double k = double(_w.size());
  if (!_w.full()) { // growing: Welford
    const double d = x - _mean;
    _mean += d / (k + 1);
    _m2 += d * (x - _mean);
  } else { // replace the oldest
    const double old = _w.oldest(), m0 = _mean;
    _mean += (x - old) / k;
    _m2 += (x - old) * (x - _mean + old - m0);
  }
  _w.push(x);
  if (++_since >= 4 * _w.capacity()) // rounding drift of the updates
    recompute();
  return _mean;
}

void MStats::recompute() {
  _since = 0;
  const auto &v = _w.sorted();
  double m = 0;
  for (double x : v)
    m += x;
  m /= double(v.size());
  double s = 0;
  for (double x : v)
    s += (x - m) * (x - m);
  _mean = m;
  _m2 = s;
}

double MStats::var() const {
  return _w.size() > 1 ? std::max(_m2, 0.0) / double(_w.size() - 1) : NAN;
}

double MStats::rms() const {
  return _w.size() ? std::sqrt(_mean * _mean + std::max(_m2, 0.0) / double(_w.size()))
                   : NAN;
}

// Drift ----------------------------------------------------------------------
Drift::Drift(unsigned bufpow, double alpha, bool auto_reset)
    : _alpha(alpha), _auto(auto_reset) {
  if (bufpow < 1 || bufpow > 16)
    throw std::invalid_argument("drift: bufpow must be 1..16");
  if (!(alpha > 0 && alpha < 1))
    throw std::invalid_argument("drift: alpha must be in (0, 1)");
  _buf.assign(std::size_t(1) << bufpow, 0.0);
}

double Drift::push(double x, double) {
  _buf[_head] = x;
  _head = (_head + 1) & (_buf.size() - 1);
  _last = x;
  const double d = x - _mean;
  _mean += d / double(++_n);
  _m2 += d * (x - _mean);

  const std::size_t B = _buf.size();
  if (_m2 <= 0 || _n <= 2 * B) {
    _p = 0.5;
  } else {
    double xbar = 0, ss = 0;
    for (double v : _buf)
      xbar += v;
    xbar /= double(B);
    for (double v : _buf)
      ss += (v - xbar) * (v - xbar);
    const double sd = std::sqrt(ss / double(B - 1));
    _p = sd > 0 ? student_t_p2((_mean - xbar) / (sd / std::sqrt(double(B))),
                               double(B - 1))
                : (_mean == xbar ? 1 : 0);
  }
  const double p = _p;
  if (_auto && p < _alpha)
    restart();
  _p = p;
  return p;
}

void Drift::restart() {
  _p = 0.5;
  _mean = _last;
  _m2 = 0;
  _n = std::isnan(_last) ? 0 : 1;
}

// Cusum ----------------------------------------------------------------------
Cusum::Cusum(double target, double k, double h, std::size_t warmup)
    : _target(target), _k(k), _h(h), _warmup(warmup) {
  if (!(k >= 0) || !(h > 0))
    throw std::invalid_argument("cusum: k must be >= 0 and h > 0");
  if (std::isnan(target) && warmup < 1)
    throw std::invalid_argument("cusum: warmup must be >= 1");
}

double Cusum::push(double x, double) {
  if (std::isnan(_target)) {
    _acc += x;
    if (++_nw >= _warmup)
      _target = _acc / double(_nw);
    return 0;
  }
  _pos = std::max(0.0, _pos + x - _target - _k);
  _neg = std::max(0.0, _neg + _target - x - _k);
  const double r = _pos > _h ? 1 : _neg > _h ? -1 : 0;
  if (r != 0)
    _pos = _neg = 0;
  return r;
}

// Cov ------------------------------------------------------------------------
void Cov::push(const double *x, std::size_t d) {
  if (d != _d) {
    _d = d;
    _n = 0;
    _mean.assign(d, 0.0);
    _c.assign(d * d, 0.0);
    _dx.assign(d, 0.0);
  }
  _n += 1;
  for (std::size_t i = 0; i < d; ++i) {
    _dx[i] = x[i] - _mean[i];
    _mean[i] += _dx[i] / _n;
  }
  for (std::size_t i = 0; i < d; ++i)
    for (std::size_t j = 0; j < d; ++j)
      _c[i * d + j] += _dx[i] * (x[j] - _mean[j]);
}

} // namespace siglua
