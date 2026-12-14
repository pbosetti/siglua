// Unit tests for siglua core (analytic references only).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "siglua/events.hpp"
#include "siglua/filters.hpp"
#include "siglua/ring.hpp"
#include "siglua/spectral.hpp"
#include "siglua/stats.hpp"
#include "siglua/time.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

using namespace siglua;

namespace {
const double PI = std::acos(-1.0);

// |a-b| <= tol * max(1, |b|)
bool close(double a, double b, double tol) {
  return std::abs(a - b) <= tol * std::max(1.0, std::abs(b));
}

std::vector<double> randvec(std::size_t n, double lo, double hi, unsigned seed = 42) {
  std::mt19937 g(seed);
  std::uniform_real_distribution<double> d(lo, hi);
  std::vector<double> v(n);
  for (auto &x : v) x = d(g);
  return v;
}

double mean_of(const double *x, std::size_t n) {
  return std::accumulate(x, x + n, 0.0) / double(n);
}
double svar_of(const double *x, std::size_t n) {
  const double m = mean_of(x, n);
  double s = 0;
  for (std::size_t i = 0; i < n; ++i) s += (x[i] - m) * (x[i] - m);
  return s / double(n - 1);
}
double gain(const std::vector<Biquad> &b, double f, double fs) {
  return std::abs(Sos(b).response(f, fs));
}
} // namespace

TEST_CASE("Stats vs two-pass") {
  const auto v = randvec(1000, -3, 5);
  Stats s;
  for (double x : v) s.push(x);
  const double n = double(v.size()), m = mean_of(v.data(), v.size());
  double m2 = 0, m3 = 0, m4 = 0, ss = 0;
  for (double x : v) {
    const double d = x - m;
    m2 += d * d, m3 += d * d * d, m4 += d * d * d * d, ss += x * x;
  }
  CHECK(s.count() == 1000);
  CHECK(close(s.mean(), m, 1e-10));
  CHECK(close(s.var(), m2 / (n - 1), 1e-10));
  CHECK(s.min() == *std::min_element(v.begin(), v.end()));
  CHECK(s.max() == *std::max_element(v.begin(), v.end()));
  CHECK(close(s.rms(), std::sqrt(ss / n), 1e-10));
  CHECK(close(s.skew(), (m3 / n) / std::pow(m2 / n, 1.5), 1e-10));
  CHECK(close(s.kurt(), (m4 / n) / ((m2 / n) * (m2 / n)) - 3, 1e-10));
}

TEST_CASE("Ewma") {
  SUBCASE("constant") {
    Ewma e(0.3);
    for (int i = 0; i < 50; ++i) e.push(4.0);
    CHECK(close(e.mean(), 4.0, 1e-12));
    CHECK(std::abs(e.var()) < 1e-12);
  }
  SUBCASE("alpha=1 tracks input") {
    Ewma e(1.0);
    for (double x : randvec(20, -1, 1)) CHECK(e.push(x) == doctest::Approx(x));
  }
  SUBCASE("tau mode, explicit times") {
    Ewma e(NAN, 2.0);
    e.push(0.0, 0.0);
    const double a = 1 - std::exp(-0.5);
    CHECK(close(e.push(10.0, 1.0), 10.0 * a, 1e-12));
    // a longer gap weighs the new sample more
    const double a2 = 1 - std::exp(-3.0 / 2.0);
    const double m = e.mean();
    CHECK(close(e.push(10.0, 4.0), m + a2 * (10.0 - m), 1e-12));
  }
}

TEST_CASE("MStats sliding window") {
  const std::size_t n = 5;
  const auto v = randvec(16 * n * 3, -10, 10);
  MStats w(n);
  for (std::size_t i = 0; i < v.size(); ++i) {
    w.push(v[i]);
    const std::size_t len = std::min(n, i + 1), s = i + 1 - len;
    std::vector<double> win(v.begin() + s, v.begin() + i + 1);
    CHECK(w.count() == double(len));
    CHECK(close(w.mean(), mean_of(win.data(), len), 1e-9));
    if (len > 1) CHECK(close(w.var(), svar_of(win.data(), len), 1e-9)); // sample variance assumed
    CHECK(w.min() == *std::min_element(win.begin(), win.end()));
    CHECK(w.max() == *std::max_element(win.begin(), win.end()));
    std::sort(win.begin(), win.end());
    if (len % 2 == 1) CHECK(close(w.median(), win[len / 2], 1e-12));
  }
}

TEST_CASE("student_t_p2 and betai") {
  CHECK(student_t_p2(2.228, 10) == doctest::Approx(0.05).epsilon(1e-3 / 0.05));
  CHECK(student_t_p2(0, 10) == doctest::Approx(1.0));
  for (double x : {0.0, 0.1, 0.5, 0.9, 1.0}) CHECK(betai(1, 1, x) == doctest::Approx(x).epsilon(1e-9));
}

TEST_CASE("Drift") {
  auto sig = [](int i) { return 10 + 0.01 * (((i * 7) % 11) - 5); };
  SUBCASE("p before and after a step") {
    Drift d(4, 0.01);
    int i = 0;
    for (; i < 100; ++i) {
      const double p = d.push(sig(i));
      if (d.count() <= 32) CHECK(p == 0.5);
      else CHECK(p >= 0.01);
    }
    for (int k = 0; k < 20; ++k) d.push(sig(i++) + 10);
    CHECK(d.p() < 0.01);
    CHECK(d.drifted() == 1);
  }
  SUBCASE("auto_reset") {
    Drift d(4, 0.01, true);
    int i = 0;
    for (; i < 100; ++i) d.push(sig(i));
    bool fired = false;
    for (int k = 0; k < 40 && !fired; ++k) {
      d.push(sig(i++) + 10);
      fired = d.drifted() == 1;
    }
    REQUIRE(fired);
    CHECK(d.count() == 1);
  }
}

TEST_CASE("Cusum") {
  auto run = [](double step, int &up, int &down, double &target) {
    Cusum c(NAN, 0.5, 5.0, 20);
    int n = 0;
    for (int i = 0; i < 120; ++i) { // stationary, within +-k of 1
      const double r = c.push(1.0 + (i % 2 ? 0.2 : -0.2));
      if (r != 0) ++n;
    }
    CHECK(n == 0);
    target = c.target();
    for (int i = 0; i < 30; ++i) {
      const double r = c.push(1.0 + step);
      if (r > 0) ++up;
      if (r < 0) ++down;
    }
  };
  int up = 0, down = 0;
  double target = NAN;
  run(+1.0, up, down, target);
  CHECK(close(target, 1.0, 1e-12));
  CHECK(up >= 1);
  CHECK(down == 0);
  up = down = 0;
  run(-1.0, up, down, target);
  CHECK(down >= 1);
  CHECK(up == 0);
}

TEST_CASE("Cov") {
  const auto x = randvec(200, -2, 2);
  Cov c, a;
  for (double xi : x) {
    const double p[2] = {xi, 2 * xi + 1}, q[2] = {xi, -3 * xi + 2};
    c.push(p, 2);
    a.push(q, 2);
  }
  CHECK(c.dim() == 2);
  CHECK(close(c.cov(0, 0), svar_of(x.data(), x.size()), 1e-10));
  CHECK(close(c.cov(0, 1), 2 * c.cov(0, 0), 1e-10));
  CHECK(close(c.corr(0, 1), 1.0, 1e-12));
  CHECK(close(a.corr(0, 1), -1.0, 1e-12));
  CHECK(close(c.mean(1), 2 * mean_of(x.data(), x.size()) + 1, 1e-10));
}

TEST_CASE("Butterworth design") {
  const double fs = 100, fc = 10;
  SUBCASE("order 2 coefficients") {
    const auto s = butter(2, Band::lowpass, fc, fs);
    REQUIRE(s.size() == 1);
    const double K = std::tan(PI * fc / fs), Q = 1 / std::sqrt(2.0);
    const double norm = 1 / (1 + K / Q + K * K);
    CHECK(s[0].b0 == doctest::Approx(K * K * norm).epsilon(1e-12));
    CHECK(s[0].b1 == doctest::Approx(2 * K * K * norm).epsilon(1e-12));
    CHECK(s[0].b2 == doctest::Approx(K * K * norm).epsilon(1e-12));
    CHECK(s[0].a1 == doctest::Approx(2 * (K * K - 1) * norm).epsilon(1e-12));
    CHECK(s[0].a2 == doctest::Approx((1 - K / Q + K * K) * norm).epsilon(1e-12));
  }
  SUBCASE("-3 dB at fc, unit gain in the pass band, orders 1..6") {
    for (int n = 1; n <= 6; ++n) {
      CAPTURE(n);
      const auto lp = butter(n, Band::lowpass, fc, fs), hp = butter(n, Band::highpass, fc, fs);
      CHECK(gain(lp, fc, fs) == doctest::Approx(1 / std::sqrt(2.0)).epsilon(1e-9));
      CHECK(gain(hp, fc, fs) == doctest::Approx(1 / std::sqrt(2.0)).epsilon(1e-9));
      CHECK(gain(lp, 0, fs) == doctest::Approx(1.0).epsilon(1e-9));
      CHECK(gain(hp, fs / 2, fs) == doctest::Approx(1.0).epsilon(1e-9));
    }
  }
  SUBCASE("bandpass and bandstop [10,20]") {
    const double f0 = (fs / PI) * std::atan(std::sqrt(std::tan(PI * 10 / fs) * std::tan(PI * 20 / fs)));
    const auto bp = butter(2, Band::bandpass, 10, fs, 20), bs = butter(2, Band::bandstop, 10, fs, 20);
    CHECK(gain(bp, f0, fs) == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(gain(bp, 10, fs) == doctest::Approx(1 / std::sqrt(2.0)).epsilon(1e-9));
    CHECK(gain(bp, 20, fs) == doctest::Approx(1 / std::sqrt(2.0)).epsilon(1e-9));
    CHECK(gain(bs, 0, fs) == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(gain(bs, f0, fs) < 1e-6);
  }
  SUBCASE("invalid arguments") {
    CHECK_THROWS_AS(butter(0, Band::lowpass, fc, fs), std::invalid_argument);
    CHECK_THROWS_AS(butter(2, Band::lowpass, 50, fs), std::invalid_argument);
    CHECK_THROWS_AS(butter(2, Band::lowpass, 60, fs), std::invalid_argument);
    CHECK_THROWS_AS(butter(2, Band::bandpass, 20, fs, 10), std::invalid_argument);
    CHECK_THROWS_AS(butter(2, Band::bandpass, 20, fs, 20), std::invalid_argument);
  }
}

TEST_CASE("Sos steady state") {
  Sos s(butter(2, Band::lowpass, 10, 100));
  for (int i = 0; i < 30; ++i) CHECK(s.push(5.0) == doctest::Approx(5.0).epsilon(1e-12));
}

TEST_CASE("notch") {
  const Biquad b = notch(10, 5, 100);
  const Sos s({b});
  CHECK(std::abs(s.response(10, 100)) < 1e-9);
  CHECK(std::abs(s.response(0, 100)) == doctest::Approx(1.0).epsilon(1e-9));
}

TEST_CASE("Fir and fir_design") {
  SUBCASE("moving average, history filled by first sample") {
    Fir f({0.5, 0.5});
    CHECK(f.push(1.0) == doctest::Approx(1.0));
    CHECK(f.push(3.0) == doctest::Approx(2.0));
  }
  auto sum = [](const std::vector<double> &h) { return std::accumulate(h.begin(), h.end(), 0.0); };
  SUBCASE("designs") {
    CHECK(sum(fir_design(Band::lowpass, 21, 10, 100)) == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(std::abs(sum(fir_design(Band::highpass, 21, 20, 100))) < 1e-2);
    CHECK_THROWS_AS(fir_design(Band::highpass, 20, 20, 100), std::invalid_argument);
  }
}

TEST_CASE("savgol") {
  const std::size_t n = 7;
  const double dt = 0.1;
  const auto sm = savgol(n, 2);
  CHECK(std::accumulate(sm.begin(), sm.end(), 0.0) == doctest::Approx(1.0).epsilon(1e-12));
  auto poly = [](double t) { return 1.0 + 2.0 * t + 3.0 * t * t; };
  auto dpoly = [](double t) { return 2.0 + 6.0 * t; };
  Fir centre(savgol(n, 2, 0, dt)), end(savgol(n, 2, 0, dt, true)), der(savgol(n, 2, 1, dt));
  for (int i = 0; i < 40; ++i) {
    const double t = i * dt, x = poly(t);
    const double yc = centre.push(x), ye = end.push(x), yd = der.push(x);
    if (i < int(n)) continue; // skip start-up fill
    const double tc = t - double(n - 1) / 2 * dt;
    CHECK(close(yc, poly(tc), 1e-9));
    CHECK(close(ye, x, 1e-9));
    CHECK(close(yd, dpoly(tc), 1e-8));
  }
}

TEST_CASE("Median") {
  Median m(3);
  m.push(1);
  m.push(5);
  CHECK(m.push(2) == 2);
  CHECK(m.push(100) == 5);
}

TEST_CASE("Hampel") {
  Hampel h(7, 3);
  for (int i = 0; i < 40; ++i) {
    const double x = 1 + 0.01 * (i % 3);
    if (i == 20) {
      const double y = h.push(100.0);
      CHECK(y >= 1.0);
      CHECK(y <= 1.02);
    } else {
      CHECK(h.push(x) == x);
    }
  }
  CHECK(h.outliers() == 1);
}

TEST_CASE("Deriv and Integ") {
  Deriv d;
  CHECK(d.push(0.0, 0.0) == 0);
  for (int i = 1; i < 10; ++i) CHECK(d.push(3.0 * i * 0.5, i * 0.5) == doctest::Approx(3.0));
  Integ in;
  double y = 0;
  for (int t = 0; t <= 10; ++t) y = in.push(2.0, t);
  CHECK(y == doctest::Approx(20.0));
  // NaN time uses the period
  Deriv d2(0.5);
  d2.push(0.0);
  CHECK(d2.push(1.0) == doctest::Approx(2.0));
  Integ i2(0.5);
  i2.push(2.0);
  i2.push(2.0);
  CHECK(i2.push(2.0) == doctest::Approx(2.0));
}

TEST_CASE("window") {
  const auto hp = window(Window::hann, 8, true), hs = window(Window::hann, 8, false);
  CHECK(hp[0] == doctest::Approx(0.0).epsilon(1e-12));
  CHECK(hp[4] == doctest::Approx(1.0));
  for (std::size_t i = 1; i < 8; ++i) CHECK(hp[i] == doctest::Approx(hp[8 - i]));
  CHECK(std::abs(hs[0]) < 1e-12);
  CHECK(std::abs(hs[7]) < 1e-12);
  for (std::size_t i = 0; i < 8; ++i) CHECK(hs[i] == doctest::Approx(hs[7 - i]));
  for (double w : window(Window::rect, 16)) CHECK(w == 1.0);
  const auto ft = window(Window::flattop, 11, false);
  for (std::size_t i = 0; i < 11; ++i) CHECK(ft[i] == doctest::Approx(ft[10 - i]).epsilon(1e-12));
}

TEST_CASE("Fft") {
  for (std::size_t n : {8u, 16u, 12u, 7u, 100u}) {
    CAPTURE(n);
    std::mt19937 g(7);
    std::uniform_real_distribution<double> d(-1, 1);
    std::vector<cplx> x(n), X(n), ref(n);
    for (auto &c : x) c = {d(g), d(g)};
    X = x;
    Fft fft(n);
    CHECK(fft.size() == n);
    fft(X.data());
    double mx = 0, ex = 0, eX = 0;
    for (std::size_t k = 0; k < n; ++k) {
      cplx s = 0;
      for (std::size_t j = 0; j < n; ++j) s += x[j] * std::polar(1.0, -2 * PI * double((j * k) % n) / double(n));
      ref[k] = s;
      mx = std::max(mx, std::abs(s));
    }
    for (std::size_t k = 0; k < n; ++k) {
      CHECK(std::abs(X[k] - ref[k]) <= 1e-9 * mx);
      ex += std::norm(x[k]);
      eX += std::norm(X[k]);
    }
    CHECK(ex == doctest::Approx(eX / double(n)).epsilon(1e-9)); // Parseval
    fft(X.data(), true);
    for (std::size_t k = 0; k < n; ++k) CHECK(std::abs(X[k] - x[k]) <= 1e-9);
  }
}

TEST_CASE("Spectrum") {
  SUBCASE("amplitude") {
    Spectrum sp(64, 64, Window::hann, 64, false);
    int done = 0;
    for (int k = 0; k < 64; ++k) {
      const bool r = sp.push(2.0 * std::sin(2 * PI * 8 * k / 64.0));
      CHECK(r == (k == 63));
      done += r;
    }
    CHECK(done == 1);
    CHECK(sp.bins() == 33);
    CHECK(sp.value()[8] == doctest::Approx(2.0).epsilon(1e-9));
    CHECK(sp.freq(8) == 8.0);
  }
  SUBCASE("PSD integrates to the variance") {
    const double fs = 100;
    const std::size_t n = 256;
    const auto x = randvec(n * 200, -1, 1);
    Spectrum sp(n, n / 2, Window::hann, fs, true);
    for (double v : x) sp.push(v);
    REQUIRE(sp.frames() > 100);
    const double var = svar_of(x.data(), x.size());
    double sum = 0;
    for (double p : sp.value()) sum += p;
    CHECK(std::abs(sum * fs / double(n) - var) <= 0.1 * var);
  }
}

TEST_CASE("Goertzel") {
  const double f = 10, fs = 100;
  Goertzel g(f, 50, fs);
  double r = NAN;
  for (int k = 0; k < 50; ++k) {
    r = g.push(1.5 * std::cos(2 * PI * f * k / fs + 0.3));
    if (k < 49) CHECK(std::isnan(r));
  }
  CHECK(r == doctest::Approx(1.5).epsilon(1e-9));
  CHECK(g.amp() == doctest::Approx(1.5).epsilon(1e-9));
  CHECK(g.phase() == doctest::Approx(0.3).epsilon(1e-9));
}

TEST_CASE("peakfreq") {
  double f[9], a[9];
  for (int i = 0; i < 9; ++i) f[i] = i, a[i] = 5 - (i - 3.3) * (i - 3.3);
  a[0] = 100; // DC must be ignored
  const auto [pf, pa] = peakfreq(f, a, 9);
  CHECK(pf == doctest::Approx(3.3).epsilon(1e-9));
  CHECK(pa == doctest::Approx(5.0).epsilon(1e-9));
}

TEST_CASE("peakfreq: large DC neighbour") {
  // DC is excluded from the search but must not wreck the interpolation
  const double f[] = {0, 1, 2, 3}, a[] = {100, 5, 1, 0.5};
  const auto [pf, pa] = peakfreq(f, a, 4);
  CHECK(pf == 1);
  CHECK(pa == 5);
}

TEST_CASE("Peaks") {
  Peaks p(0.5);
  std::vector<int> ev;
  for (int k = 0; k < 300; ++k) {
    const double t = k / 100.0, r = p.push(std::sin(2 * PI * t), t);
    if (r == 0) continue;
    ev.push_back(int(r));
    if (r > 0) {
      CHECK(p.peak() == doctest::Approx(1.0).epsilon(1e-6));
      CHECK(std::fmod(p.peak_t() - 0.25 + 1e-9, 1.0) < 2e-9); // maxima at 0.25 + m
    } else {
      CHECK(p.valley() == doctest::Approx(-1.0).epsilon(1e-6));
      CHECK(std::fmod(p.valley_t() - 0.75 + 1e-9, 1.0) < 2e-9);
    }
  }
  REQUIRE(ev.size() >= 4);
  CHECK(ev[0] == 1);
  for (std::size_t i = 1; i < ev.size(); ++i) CHECK(ev[i] == -ev[i - 1]);
}

TEST_CASE("Schmitt") {
  SUBCASE("sine crossings") {
    Schmitt s(0, 0);
    const double t0 = 0.5 / (4 * PI); // x = sin(4 pi t - 0.5) rises through 0 at t0 + m/2
    int m = 0;
    for (int k = 0; k < 2000; ++k) {
      const double t = k / 1000.0;
      s.push(std::sin(4 * PI * t - 0.5), t);
      if (s.edge() == 1) {
        CHECK(std::abs(s.t() - (t0 + m / 2.0)) < 1e-4);
        ++m;
      }
    }
    CHECK(m == 4);
    CHECK(s.freq() == doctest::Approx(2.0).epsilon(1e-3));
  }
  SUBCASE("hysteresis suppresses chatter") {
    const auto n = randvec(1000, -0.3, 0.3);
    Schmitt s(-0.5, 0.5), plain(0, 0);
    for (double x : n) s.push(x), plain.push(x);
    CHECK(s.count() == 0);
    CHECK(plain.count() > 10);
  }
}

TEST_CASE("parse_iso8601") {
  for (const char *s : {"2024-06-01T12:34:56.5Z", "2024-06-01T14:34:56.5+02:00",
                        "2024-06-01 12:34:56.5", "2024-06-01T14:34:56.5+0200",
                        "2024-06-01t12:34:56.5"}) {
    CAPTURE(s);
    const auto r = parse_iso8601(s);
    REQUIRE(r.has_value());
    CHECK(*r == doctest::Approx(1717245296.5).epsilon(1e-12));
  }
  CHECK_FALSE(parse_iso8601("yesterday").has_value());
}

TEST_CASE("Clock") {
  Clock c;
  c.period = 0.5;
  CHECK(c.tick(NAN) == 0);
  CHECK(std::isnan(c.dt));
  CHECK(c.tick(NAN) == 0.5);
  CHECK(c.dt == 0.5);
  CHECK(c.tick(10.0) == 10.0);
  CHECK(c.dt == 9.5);
}

TEST_CASE("Rate") {
  Rate r;
  for (int i = 0; i < 300; ++i) r.push(0.01 * i);
  CHECK(r.fs() == doctest::Approx(100.0).epsilon(1e-9));
  CHECK(r.dt() == doctest::Approx(0.01).epsilon(1e-9));
  CHECK(std::abs(r.jitter()) < 1e-9);
  r.push(1.0); // earlier than the last time: ignored
  CHECK(r.fs() == doctest::Approx(100.0).epsilon(1e-9));
}

TEST_CASE("Resampler") {
  const double x0 = 0, x1 = 10, x2 = 20;
  auto feed = [&](Resampler &rs, std::vector<double> &ts, std::vector<double> &xs) {
    rs.push(0, &x0, 1, ts, xs);
    rs.push(1, &x1, 1, ts, xs);
    rs.push(2, &x2, 1, ts, xs);
  };
  std::vector<double> ts, xs;
  SUBCASE("linear") {
    Resampler rs(2.0, true);
    feed(rs, ts, xs);
    REQUIRE(ts.size() == 5);
    REQUIRE(xs.size() == 5);
    for (std::size_t i = 0; i < 5; ++i) {
      CHECK(ts[i] == doctest::Approx(0.5 * double(i)).epsilon(1e-12));
      CHECK(xs[i] == doctest::Approx(5.0 * double(i)).epsilon(1e-12));
    }
    // out-of-order sample is dropped and does not disturb the next interval
    const double bad = 99, x3 = 30;
    std::vector<double> t2, x2v;
    rs.push(1.5, &bad, 1, t2, x2v);
    CHECK(t2.empty());
    rs.push(3, &x3, 1, t2, x2v);
    REQUIRE(t2.size() == 2);
    CHECK(x2v[0] == doctest::Approx(25.0));
    CHECK(x2v[1] == doctest::Approx(30.0));
  }
  SUBCASE("hold") {
    Resampler rs(2.0, false);
    feed(rs, ts, xs);
    const std::vector<double> want = {0, 0, 10, 10, 20};
    REQUIRE(xs.size() == want.size());
    for (std::size_t i = 0; i < want.size(); ++i) CHECK(xs[i] == doctest::Approx(want[i]));
  }
  SUBCASE("change of n restarts") {
    Resampler rs(2.0, true);
    feed(rs, ts, xs);
    const double y[2] = {1, 2};
    std::vector<double> t2, x2v;
    rs.push(5, y, 2, t2, x2v);
    CHECK(x2v.size() == 2 * t2.size());
    for (double t : t2) CHECK(t >= 5.0 - 1e-12); // nothing interpolated across the restart
  }
}

// ---------------------------------------------------------------- Acf / pacf / Autocorr
namespace {
std::vector<double> naive_acf(const std::vector<double> &x) {
  const std::size_t n = x.size();
  const double m = std::accumulate(x.begin(), x.end(), 0.0) / double(n);
  std::vector<double> c(n, 0.0);
  for (std::size_t k = 0; k < n; ++k)
    for (std::size_t t = 0; t + k < n; ++t) c[k] += (x[t] - m) * (x[t + k] - m);
  for (std::size_t k = 1; k < n; ++k) c[k] /= c[0];
  c[0] = 1.0;
  return c;
}

std::vector<double> run_pacf(const std::vector<double> &r) {
  const std::size_t ml = r.size() - 1;
  std::vector<double> phi(ml + 1), work(2 * (ml + 1));
  pacf(r.data(), ml, phi.data(), work.data());
  return phi;
}

// Solve the k x k Toeplitz Yule-Walker system by Gaussian elimination; returns the last coefficient.
double yw_last(const std::vector<double> &r, std::size_t k) {
  std::vector<std::vector<double>> a(k, std::vector<double>(k + 1));
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < k; ++j) a[i][j] = r[i > j ? i - j : j - i];
    a[i][k] = r[i + 1];
  }
  for (std::size_t c = 0; c < k; ++c) {
    std::size_t p = c;
    for (std::size_t i = c + 1; i < k; ++i)
      if (std::abs(a[i][c]) > std::abs(a[p][c])) p = i;
    std::swap(a[c], a[p]);
    for (std::size_t i = c + 1; i < k; ++i) {
      const double f = a[i][c] / a[c][c];
      for (std::size_t j = c; j <= k; ++j) a[i][j] -= f * a[c][j];
    }
  }
  std::vector<double> x(k);
  for (std::size_t i = k; i-- > 0;) {
    double s = a[i][k];
    for (std::size_t j = i + 1; j < k; ++j) s -= a[i][j] * x[j];
    x[i] = s / a[i][i];
  }
  return x[k - 1];
}
} // namespace

TEST_CASE("Acf matches the naive biased estimator") {
  for (std::size_t n : {2, 7, 50, 64, 100}) {
    const auto x = randvec(n, -1.0, 3.0, unsigned(n));
    Acf acf(n, n - 1);
    std::vector<double> r(n);
    REQUIRE(acf(x.data(), r.data()));
    const auto want = naive_acf(x);
    for (std::size_t k = 0; k < n; ++k) CHECK(close(r[k], want[k], 1e-12));
  }
}

TEST_CASE("Acf edge cases") {
  Acf acf(8, 4);
  const std::vector<double> c(8, 3.0);
  std::vector<double> r(5, -7.0);
  CHECK_FALSE(acf(c.data(), r.data()));
  CHECK(r[0] == -7.0); // untouched
  CHECK_THROWS_AS(Acf(1, 0), std::invalid_argument);
  CHECK_THROWS_AS(Acf(0, 0), std::invalid_argument);
  CHECK_THROWS_AS(Acf(8, 8), std::invalid_argument);
  CHECK_NOTHROW(Acf(8, 7));
}

TEST_CASE("pacf of theoretical ACFs") {
  SUBCASE("AR(1)") {
    std::vector<double> r(11);
    for (std::size_t k = 0; k < r.size(); ++k) r[k] = std::pow(0.6, double(k));
    const auto p = run_pacf(r);
    CHECK(close(p[0], 1.0, 1e-12));
    CHECK(close(p[1], 0.6, 1e-12));
    for (std::size_t k = 2; k < p.size(); ++k) CHECK(close(p[k], 0.0, 1e-12));
  }
  SUBCASE("AR(2)") {
    const double p1 = 0.5, p2 = -0.3;
    std::vector<double> r(11);
    r[0] = 1;
    r[1] = p1 / (1 - p2);
    for (std::size_t k = 2; k < r.size(); ++k) r[k] = p1 * r[k - 1] + p2 * r[k - 2];
    const auto p = run_pacf(r);
    CHECK(close(p[1], r[1], 1e-12));
    CHECK(close(p[2], -0.3, 1e-12));
    for (std::size_t k = 3; k < p.size(); ++k) CHECK(close(p[k], 0.0, 1e-12));
  }
  SUBCASE("vs Yule-Walker solve on a data ACF") {
    const auto x = randvec(200, -1.0, 1.0, 7);
    Acf acf(200, 5);
    std::vector<double> r(6);
    REQUIRE(acf(x.data(), r.data()));
    const auto p = run_pacf(r);
    CHECK(p[0] == 1.0);
    for (std::size_t k = 1; k <= 5; ++k) CHECK(close(p[k], yw_last(r, k), 1e-10));
  }
}

TEST_CASE("Autocorr frames") {
  const std::size_t n = 32, ml = 6, hop = 5;
  const auto x = randvec(100, -1.0, 1.0, 3);
  Autocorr ac(n, ml, hop);
  Acf acf(n, ml);
  std::size_t frames = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    const bool ready = ac.push(x[i]);
    const bool expect = i + 1 >= n && (i + 1 - n) % hop == 0;
    REQUIRE(ready == expect);
    if (!ready) continue;
    ++frames;
    std::vector<double> r(ml + 1), ph(ml + 1), work(2 * (ml + 1));
    REQUIRE(acf(x.data() + i + 1 - n, r.data()));
    pacf(r.data(), ml, ph.data(), work.data());
    REQUIRE(ac.acf().size() == ml + 1);
    REQUIRE(ac.pacf().size() == ml + 1);
    for (std::size_t k = 0; k <= ml; ++k) {
      CHECK(close(ac.acf()[k], r[k], 1e-12));
      CHECK(close(ac.pacf()[k], ph[k], 1e-12));
    }
  }
  CHECK(ac.frames() == frames);
  CHECK(frames == (x.size() - n) / hop + 1);
}

TEST_CASE("Autocorr constant window gives NaN") {
  Autocorr ac(8, 3, 8);
  bool ready = false;
  for (int i = 0; i < 8; ++i) ready = ac.push(2.0);
  REQUIRE(ready);
  for (double v : ac.acf()) CHECK(std::isnan(v));
  for (double v : ac.pacf()) CHECK(std::isnan(v));
}
