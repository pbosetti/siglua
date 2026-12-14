#include "siglua/threephase.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace siglua {

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2 * kPi;
const double kS3 = std::sqrt(3.0);
const double kS2 = std::sqrt(2.0);
const double kS23 = std::sqrt(2.0 / 3.0);

// Gain of the Catmull-Rom resampling at w rad/sample: the component at w of
// the interpolated e^{jwn}, int_0^1 sum_m c_m(u) e^{jwm} e^{-jwu} du (the
// kernel's Fourier transform), by 8-point Gauss-Legendre.
double cr_gain(double w) {
  static const double xg[4] = {0.1834346424956498, 0.5255324099163290,
                               0.7966664774136267, 0.9602898564975363};
  static const double wg[4] = {0.3626837833783620, 0.3137066458778873,
                               0.2223810344533745, 0.1012285362903763};
  const cplx e1 = std::polar(1.0, w), em = std::conj(e1), e2 = e1 * e1;
  double sum = 0;
  for (int i = 0; i < 8; ++i) {
    const double u = 0.5 + 0.5 * (i < 4 ? -xg[i] : xg[i - 4]), wt = 0.5 * wg[i % 4];
    const double u2 = u * u, u3 = u2 * u;
    const cplx g = 0.5 * (-u3 + 2 * u2 - u) * em + (1.5 * u3 - 2.5 * u2 + 1) +
                   0.5 * (-3 * u3 + 4 * u2 + u) * e1 + 0.5 * (u3 - u2) * e2;
    sum += wt * (g * std::polar(1.0, -w * u)).real();
  }
  return sum;
}

double wrap(double a) {
  a = std::fmod(a, kTwoPi);
  return a < 0 ? a + kTwoPi : a;
}
} // namespace

std::array<double, 3> clarke(double a, double b, double c, bool pi) {
  if (pi)
    return {kS23 * (a - 0.5 * b - 0.5 * c), (b - c) / kS2, (a + b + c) / kS3};
  return {(2 * a - b - c) / 3, (b - c) / kS3, (a + b + c) / 3};
}

std::array<double, 3> iclarke(double al, double be, double z, bool pi) {
  if (pi) {
    const double k = kS23, z0 = z / kS3;
    return {k * al + z0, k * (-0.5 * al + kS3 / 2 * be) + z0,
            k * (-0.5 * al - kS3 / 2 * be) + z0};
  }
  return {al + z, -0.5 * al + kS3 / 2 * be + z, -0.5 * al - kS3 / 2 * be + z};
}

std::array<double, 3> park(double a, double b, double c, double th, bool pi) {
  const auto ab = clarke(a, b, c, pi);
  const double cs = std::cos(th), sn = std::sin(th);
  return {ab[0] * cs + ab[1] * sn, -ab[0] * sn + ab[1] * cs, ab[2]};
}

std::array<double, 3> ipark(double d, double q, double z, double th, bool pi) {
  const double cs = std::cos(th), sn = std::sin(th);
  return iclarke(d * cs - q * sn, d * sn + q * cs, z, pi);
}

std::pair<double, double> pq(const double *v, const double *i) {
  return {v[0] * i[0] + v[1] * i[1] + v[2] * i[2],
          ((v[1] - v[2]) * i[0] + (v[2] - v[0]) * i[1] + (v[0] - v[1]) * i[2]) / kS3};
}

// ---------------------------------------------------------------- Pll

// SOGI by Tustin with prewarping: xw = 2 tan(w T / 2), gain k = sqrt(2).
// d/x = k w s / (s^2 + k w s + w^2), q/x = k w^2 / (s^2 + k w s + w^2).
void Pll::Sogi::step(double x, double xw, double &d, double &q) {
  constexpr double k = 1.4142135623730951;
  const double den = 4 + 2 * k * xw + xw * xw;
  const double a1 = (2 * xw * xw - 8) / den, a2 = (4 - 2 * k * xw + xw * xw) / den;
  const double bd = 2 * k * xw / den, bq = k * xw * xw / den;
  d = bd * (x - x2) - a1 * d1 - a2 * d2;
  q = bq * (x + 2 * x1 + x2) - a1 * q1 - a2 * q2;
  x2 = x1;
  x1 = x;
  d2 = d1;
  d1 = d;
  q2 = q1;
  q1 = q;
}

Pll::Pll(double fs, double f0, double bw) {
  if (!(fs > 0) || !(f0 > 0) || !(fs >= 10 * f0))
    throw std::invalid_argument("pll: need fs >= 10 f0 > 0");
  if (!(bw > 0) || !(bw < f0))
    throw std::invalid_argument("pll: need 0 < bw < f0");
  _T = 1 / fs;
  _w0 = _w = kTwoPi * f0;
  const double wn = kTwoPi * bw;
  _kp = 2 * 0.7071067811865476 * wn;
  _ki = wn * wn;
}

double Pll::freq() const { return _w / kTwoPi; }

void Pll::freeze(double f) {
  _hold = true;
  _w = std::clamp(kTwoPi * f, 0.5 * _w0, 1.5 * _w0);
  _integ = std::clamp(_w - _w0, -0.5 * _w0, 0.5 * _w0);
}

void Pll::push(double va, double vb, double vc) {
  const double al = (2 * va - vb - vc) / 3, be = (vb - vc) / kS3;
  const double xw = 2 * std::tan(_w * _T / 2);
  double da, qa, db, qb;
  _sa.step(al, xw, da, qa);
  _sb.step(be, xw, db, qb);
  const double ap = (da - qb) / 2, bp = (qa + db) / 2; // positive sequence
  const double an = (da + qb) / 2, bn = (db - qa) / 2; // negative sequence
  _amp = std::hypot(ap, bp);
  _amp_neg = std::hypot(an, bn);
  const double prev = _cur;
  _cur = _theta;
  _step = wrap(_cur - prev);
  double e = 0;
  if (!_hold && _amp > 1e-12)
    e = (-std::sin(_theta) * ap + std::cos(_theta) * bp) / _amp;
  if (!_hold)
    _integ = std::clamp(_integ + _ki * e * _T, -0.5 * _w0, 0.5 * _w0);
  _w = std::clamp(_w0 + _kp * e + _integ, 0.5 * _w0, 1.5 * _w0);
  _theta = wrap(_theta + _w * _T);
}

// ---------------------------------------------------------------- Grid

namespace {
const GridConfig &validated(const GridConfig &c) {
  auto bad = [](const char *m) { throw std::invalid_argument(std::string("grid: ") + m); };
  if (!(c.f0 > 0)) bad("f0 must be > 0");
  if (!(c.fs >= 20 * c.f0)) bad("fs is required and must be >= 20 f0");
  if (c.harmonics < 1 || c.harmonics >= GridResult::kMaxH)
    bad("harmonics must be in 1..63");
  if (!(c.harmonics * c.f0 < c.fs / 2)) bad("harmonics * f0 must be below fs / 2");
  if (c.hwin < 0) bad("hwin must be >= 0");
  if (!(c.bw > 0 && c.bw < c.f0)) bad("bw must be in (0, f0)");
  if (!std::isnan(c.vnom) && !(c.vnom > 0)) bad("vnom must be > 0");
  if (!(0 < c.interruption && c.interruption < c.sag && c.sag < 1 && 1 < c.swell))
    bad("need 0 < interruption < sag < 1 < swell");
  if (!(c.hyst >= 0 && c.sag + c.hyst < 1 && c.swell - c.hyst > 1))
    bad("hyst must be >= 0 and keep sag + hyst < 1 < swell - hyst");
  return c;
}
} // namespace

Grid::Grid(const GridConfig &c)
    : _c(validated(c)), _pll(_c.fs, _c.f0, _c.bw), _clk{1 / _c.fs}, _fft(kM) {
  if (_c.hwin == 0) _c.hwin = std::max(1, int(std::lround(0.2 * _c.f0)));
  _wring.resize(std::size_t(std::lround(_c.fs / _c.f0)));
  restart();
}

void Grid::reset() {
  _swap = false;
  _clk = Clock{1 / _c.fs};
  _events.clear();
  restart();
}

void Grid::restart() {
  _pll = Pll(_c.fs, _c.f0, _c.bw);
  const int rot = _swap ? -1 : 1;
  _r = GridResult{};
  _r.rotation = rot;
  _hn = 0;
  _m = -1;
  _npts = 0;
  _partial = true;
  _hold = false;
  _aref = 0;
  _tstart = _fgood = NAN;
  _negcount = 0;
  std::fill(&_hacc[0][0], &_hacc[0][0] + 6 * GridResult::kMaxH, 0.0);
  _hcount = 0;
  _fn = 0;
  std::fill(_wring.begin(), _wring.end(), kTwoPi * _c.f0 / _c.fs);
  _wsum = kTwoPi * _c.f0 / _c.fs * double(_wring.size());
  _wi = 0;
  _in_sag = _in_swell = _sag_int = false;
}

bool Grid::push(const double *v, const double *i, double t) {
  const double tt = _clk.tick(t);
  const int n = nch();
  double x[6];
  // Internally the system is always abc: an acb input has b and c swapped.
  const int b = _swap ? 2 : 1, c = _swap ? 1 : 2;
  x[0] = v[0], x[1] = v[b], x[2] = v[c];
  if (_c.currents) x[3] = i[0], x[4] = i[b], x[5] = i[c];

  _pll.push(x[0], x[1], x[2]);
  const double amp = _pll.amp(), neg = _pll.amp_neg();
  if (!std::isnan(_c.vnom))
    _aref = _c.vnom * kS2;
  else if (!_hold)
    _aref += (amp - _aref) * (1 - std::exp(-_clk.period / 2.0)); // tau 2 s
  const bool hold = amp < 0.1 * _aref;
  if (hold && !_hold && !std::isnan(_fgood))
    _pll.freeze(_fgood);
  else
    _pll.hold(hold);
  _hold = hold;

  // Sustained (one cycle) negative sequence dominance: the rotation is acb.
  if (neg > 2 * amp && neg > 0.1 * _aref) {
    if (++_negcount > long(_c.fs / _c.f0)) {
      _swap = !_swap;
      restart();
      return false;
    }
  } else {
    _negcount = 0;
  }

  // History of the last 4 samples, phases relative to the current cycle.
  if (_hn == 4) std::copy(_h + 1, _h + 4, _h);
  Hist &h = _h[_hn == 4 ? 3 : _hn];
  if (_hn == 0) {
    _phase = h.phi = _pll.theta();
  } else if (_hold) { // free-run at the held PLL frequency
    _phase = wrap(_phase + _pll.step());
    h.phi = (&h - 1)->phi + _pll.step();
  } else {
    const std::size_t W = _wring.size();
    _wsum += _pll.step() - _wring[_wi];
    _wring[_wi] = _pll.step();
    if (++_wi == W) { // recompute against rounding drift
      _wi = 0;
      _wsum = 0;
      for (double w : _wring) _wsum += w;
    }
    double d = _wsum / double(W);
    d += std::remainder(_pll.theta() - (_phase + d), kTwoPi) * (_clk.period / 0.05);
    _phase = wrap(_phase + d);
    h.phi = (&h - 1)->phi + d;
  }
  h.t = tt;
  std::copy(x, x + n, h.x);
  if (_hn < 4) ++_hn;
  if (_hn < 4) return false;

  Hist &h0 = _h[0], &h1 = _h[1], &h2 = _h[2], &h3 = _h[3];
  if (_m < 0) { // first interval: start at the next grid point, partial cycle
    while (h1.phi >= kTwoPi)
      for (auto &e : _h) e.phi -= kTwoPi;
    _m = int(std::floor(h1.phi * kM / kTwoPi)) + 1;
  }

  bool done = false;
  for (;;) {
    double g = kTwoPi * _m / kM;
    if (g > h2.phi) break;
    const double u = (g - h1.phi) / (h2.phi - h1.phi);
    const double tg = h1.t + u * (h2.t - h1.t);
    if (_m == kM) {
      done = finish_cycle(tg) || done;
      for (auto &e : _h) e.phi -= kTwoPi;
      _m = 0;
    } else if (_m == kM / 2) {
      half_cycle(tg);
    }
    for (int k = 0; k < n; ++k) {
      const double p0 = h0.x[k], p1 = h1.x[k], p2 = h2.x[k], p3 = h3.x[k];
      _buf[k][_m] = p1 + 0.5 * u *
                             (p2 - p0 +
                              u * (2 * p0 - 5 * p1 + 4 * p2 - p3 +
                                   u * (3 * (p1 - p2) + p3 - p0)));
    }
    ++_npts;
    ++_m;
  }
  return done;
}

void Grid::half_cycle(double t) {
  if (_npts < kM) return;
  std::array<double, 3> u{};
  for (int k = 0; k < 3; ++k) {
    double s = 0;
    for (int j = 0; j < kM; ++j) s += _buf[k][j] * _buf[k][j];
    u[k] = std::sqrt(s / kM);
  }
  _r.urms_half = {u[0], u[_swap ? 2 : 1], u[_swap ? 1 : 2]};
  if (!std::isnan(_c.vnom)) events_update(t);
}

void Grid::events_update(double t) {
  double mn = INFINITY, mx = -INFINITY;
  unsigned below = 0, above = 0;
  bool all_int = true, all_up = true, all_down = true;
  for (int k = 0; k < 3; ++k) {
    const double u = _r.urms_half[k] / _c.vnom;
    mn = std::min(mn, u);
    mx = std::max(mx, u);
    if (u < _c.sag) below |= 1u << k;
    if (u > _c.swell) above |= 1u << k;
    all_int = all_int && u < _c.interruption;
    all_up = all_up && u > _c.sag + _c.hyst;
    all_down = all_down && u < _c.swell - _c.hyst;
  }
  if (!_in_sag) {
    if (below) {
      _in_sag = true;
      _sag_t = t;
      _sag_min = mn;
      _sag_ph = below;
      _sag_int = all_int;
    }
  } else {
    _sag_min = std::min(_sag_min, mn);
    _sag_ph |= below;
    _sag_int = _sag_int || all_int;
    if (all_up) {
      _events.push_back({_sag_int ? GridEvent::interruption : GridEvent::sag, _sag_t,
                         t - _sag_t, _sag_min, _sag_ph});
      _in_sag = false;
    }
  }
  if (!_in_swell) {
    if (above) {
      _in_swell = true;
      _swell_t = t;
      _swell_max = mx;
      _swell_ph = above;
    }
  } else {
    _swell_max = std::max(_swell_max, mx);
    _swell_ph |= above;
    if (all_down) {
      _events.push_back({GridEvent::swell, _swell_t, t - _swell_t, _swell_max, _swell_ph});
      _in_swell = false;
    }
  }
}

bool Grid::finish_cycle(double tend) {
  half_cycle(tend);
  const double tstart = _tstart;
  _tstart = tend;
  if (_partial) {
    _partial = false;
    return false;
  }
  const int n = nch(), H = _c.harmonics;
  // Internal index of the input phases a, b, c.
  const int ia[3] = {0, _swap ? 2 : 1, _swap ? 1 : 2};
  GridResult &r = _r;

  const double fprev = r.f;
  r.t = tend;
  r.f = 1 / (tend - tstart);
  _tring[_fn % 6] = tend;
  _fring[_fn % 6] = r.f;
  ++_fn;
  const std::size_t nr = std::min<std::size_t>(_fn, 6);
  if (nr >= 2) {
    const std::size_t o = (_fn - nr) % 6, l = (_fn - 1) % 6;
    r.rocof = (_fring[l] - _fring[o]) / (_tring[l] - _tring[o]);
  }
  ++r.cycles;
  r.locked = !_hold && r.cycles >= 3 && std::abs(r.f - fprev) < 0.002 * _c.f0;
  if (r.locked) _fgood = r.f;

  // Harmonic magnitudes are corrected for the interpolator's attenuation.
  double gain[GridResult::kMaxH];
  for (int hh = 1; hh <= H; ++hh)
    gain[hh] = cr_gain(std::min(kPi, kTwoPi * hh * r.f / _c.fs));
  cplx ph[6];
  double rms[6], hmag[6][GridResult::kMaxH];
  for (int k = 0; k < n; ++k) {
    double s = 0;
    for (int j = 0; j < kM; ++j) {
      s += _buf[k][j] * _buf[k][j];
      _work[j] = _buf[k][j];
    }
    rms[k] = std::sqrt(s / kM);
    _fft(_work.data());
    const double sc = 2.0 / kM / kS2; // bin -> RMS phasor
    ph[k] = _work[1] * (sc / gain[1]);
    hmag[k][0] = std::abs(_work[0]) / kM;
    for (int hh = 1; hh <= H; ++hh) {
      const double a = std::abs(_work[hh]) * sc / gain[hh];
      hmag[k][hh] = a;
      _hacc[k][hh] += a * a;
    }
    _hacc[k][0] += hmag[k][0] * hmag[k][0];
  }

  // Line-to-line RMS, internal pairs 01, 12, 20.
  double ll[3];
  for (int k = 0; k < 3; ++k) {
    const int k2 = (k + 1) % 3;
    double s = 0;
    for (int j = 0; j < kM; ++j) {
      const double d = _buf[k][j] - _buf[k2][j];
      s += d * d;
    }
    ll[k] = std::sqrt(s / kM);
  }
  // ab, bc, ca: internal 01, 12, 20 (abc) or 20, 12, 01 (acb).
  r.vll = _swap ? std::array<double, 3>{ll[2], ll[1], ll[0]}
                : std::array<double, 3>{ll[0], ll[1], ll[2]};

  const cplx a(-0.5, kS3 / 2), a2 = std::conj(a);
  auto seq = [&](const cplx *p) {
    return std::array<cplx, 3>{(p[0] + p[1] + p[2]) / 3.0,
                               (p[0] + a * p[1] + a2 * p[2]) / 3.0,
                               (p[0] + a2 * p[1] + a * p[2]) / 3.0};
  };
  r.vseq = seq(ph);
  for (int k = 0; k < 3; ++k) {
    r.vrms[k] = rms[ia[k]];
    r.v1[k] = ph[ia[k]];
  }
  if (_c.currents) {
    r.iseq = seq(ph + 3);
    r.ptot = r.qtot = r.stot = 0;
    for (int k = 0; k < 3; ++k) {
      const int m = ia[k];
      double p = 0;
      for (int j = 0; j < kM; ++j) p += _buf[m][j] * _buf[m + 3][j];
      p /= kM;
      const cplx s1 = ph[m] * std::conj(ph[m + 3]);
      r.irms[k] = rms[m + 3];
      r.i1[k] = ph[m + 3];
      r.p[k] = p;
      r.q[k] = s1.imag();
      r.s[k] = rms[m] * rms[m + 3];
      r.pf[k] = r.s[k] > 0 ? p / r.s[k] : NAN;
      r.dpf[k] = std::abs(s1) > 0 ? s1.real() / std::abs(s1) : NAN;
      r.ptot += p;
      r.qtot += r.q[k];
      r.stot += r.s[k];
    }
    r.pftot = r.stot > 0 ? r.ptot / r.stot : NAN;
  }

  if (!r.locked) { // harmonic windows hold only locked cycles (no lock-in transient)
    std::fill(&_hacc[0][0], &_hacc[0][0] + 6 * GridResult::kMaxH, 0.0);
    _hcount = 0;
  } else if (++_hcount >= _c.hwin) {
    for (int k = 0; k < n; ++k) {
      double *out = k < 3 ? r.vh[ia[k]] : r.ih[ia[k - 3]];
      double thd = 0;
      for (int hh = 0; hh <= H; ++hh) {
        out[hh] = std::sqrt(_hacc[k][hh] / _hcount);
        if (hh >= 2) thd += out[hh] * out[hh];
        _hacc[k][hh] = 0;
      }
      (k < 3 ? r.vthd[ia[k]] : r.ithd[ia[k - 3]]) =
          out[1] > 0 ? 100 * std::sqrt(thd) / out[1] : NAN;
    }
    _hcount = 0;
    ++r.hwindows;
  }
  return true;
}

} // namespace siglua
