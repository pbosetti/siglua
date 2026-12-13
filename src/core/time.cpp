#include "siglua/time.hpp"

#include <cstdio>
#include <stdexcept>

namespace siglua {

std::optional<double> parse_iso8601(const char *s) {
  int Y, M, D, h, m;
  double sec;
  char sep;
  int n = 0;
  if (std::sscanf(s, "%4d-%2d-%2d%c%2d:%2d:%lf%n", &Y, &M, &D, &sep, &h, &m,
                  &sec, &n) != 7 ||
      (sep != 'T' && sep != 't' && sep != ' '))
    return std::nullopt;
  // days from civil (H. Hinnant), proleptic Gregorian calendar
  const int y = Y - (M <= 2);
  const int era = (y >= 0 ? y : y - 399) / 400;
  const unsigned yoe = unsigned(y - era * 400);
  const unsigned doy = (153 * (M + (M > 2 ? -3 : 9)) + 2) / 5 + D - 1;
  const unsigned doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  const double days = double(era) * 146097 + double(doe) - 719468;
  double t = days * 86400 + h * 3600 + m * 60 + sec;
  const char *zone = s + n;
  if (*zone == '+' || *zone == '-') {
    int zh = 0, zm = 0;
    if (std::sscanf(zone + 1, "%2d:%2d", &zh, &zm) < 1 &&
        std::sscanf(zone + 1, "%2d%2d", &zh, &zm) < 1)
      return std::nullopt;
    t -= (*zone == '+' ? 1 : -1) * (zh * 3600 + zm * 60);
  }
  return t;
}

Rate::Rate(double alpha) : _a(alpha) {
  if (!(alpha > 0 && alpha <= 1))
    throw std::invalid_argument("rate: alpha must be in (0, 1]");
}

double Rate::push(double t) {
  if (!std::isnan(_t) && t > _t) {
    const double dt = t - _t;
    if (_n++ == 0) {
      _m = dt;
    } else {
      const double d = dt - _m, inc = _a * d;
      _m += inc;
      _v = (1 - _a) * (_v + d * inc);
    }
  }
  if (std::isnan(_t) || t > _t)
    _t = t;
  return fs();
}

Resampler::Resampler(double fs, bool linear, double maxgap)
    : _fs(fs), _maxgap(maxgap), _lin(linear) {
  if (!(fs > 0))
    throw std::invalid_argument("resample: fs must be positive");
  if (!(maxgap >= 1))
    throw std::invalid_argument("resample: maxgap must be >= 1");
}

void Resampler::emit(double tg, double t, const double *x, std::size_t n,
                     std::vector<double> &ts, std::vector<double> &xs) const {
  ts.push_back(tg);
  const double w = t > _tp ? (tg - _tp) / (t - _tp) : 1;
  for (std::size_t i = 0; i < n; ++i)
    xs.push_back(_lin ? _xp[i] + w * (x[i] - _xp[i]) : (tg < t ? _xp[i] : x[i]));
}

void Resampler::push(double t, const double *x, std::size_t n,
                     std::vector<double> &ts, std::vector<double> &xs) {
  const bool first = std::isnan(_tp) || n != _xp.size();
  if (!first && !(t > _tp))
    return; // repeated or out of order
  if (first || (t - _tp) * _fs > _maxgap) {
    _xp.assign(x, x + n); // restart: the grid begins at this sample
    _tp = t;
    _k = (long long)std::ceil(t * _fs);
  }
  for (double tg; (tg = double(_k) / _fs) <= t; ++_k)
    emit(tg, t, x, n, ts, xs);
  _xp.assign(x, x + n);
  _tp = t;
}

} // namespace siglua
