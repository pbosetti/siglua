// Unit tests for siglua core (analytic references only).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "siglua/events.hpp"
#include "siglua/filters.hpp"
#ifdef SIGLUA_HAS_EIGEN
#include "siglua/linalg.hpp"
#endif
#include "siglua/ring.hpp"
#include "siglua/spectral.hpp"
#include "siglua/stats.hpp"
#include "siglua/threephase.hpp"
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
  for (bool sorted : {true, false}) {
    CAPTURE(sorted);
    MStats w(n, sorted);
    for (std::size_t i = 0; i < v.size(); ++i) {
      w.push(v[i]);
      const std::size_t len = std::min(n, i + 1), s = i + 1 - len;
      std::vector<double> win(v.begin() + s, v.begin() + i + 1);
      CHECK(w.count() == double(len));
      const double m = mean_of(win.data(), len);
      CHECK(close(w.mean(), m, 1e-9));
      if (len > 1) CHECK(close(w.var(), svar_of(win.data(), len), 1e-9)); // sample variance assumed
      double m2 = 0, m3 = 0, m4 = 0;
      for (double x : win) m2 += (x - m) * (x - m), m3 += std::pow(x - m, 3), m4 += std::pow(x - m, 4);
      if (len > 2) CHECK(close(w.skew(), std::sqrt(double(len)) * m3 / std::pow(m2, 1.5), 1e-7));
      if (len > 3) CHECK(close(w.kurt(), double(len) * m4 / (m2 * m2) - 3, 1e-7));
      CHECK(close(w.rms(), std::sqrt(m * m + m2 / double(len)), 1e-9));
      CHECK(w.min() == *std::min_element(win.begin(), win.end()));
      CHECK(w.max() == *std::max_element(win.begin(), win.end()));
      std::sort(win.begin(), win.end());
      if (sorted && len % 2 == 1) CHECK(close(w.median(), win[len / 2], 1e-12));
      if (sorted) {
        const double pos = 0.25 * double(len - 1), fl = std::floor(pos);
        const std::size_t j = std::size_t(fl);
        const double q = j + 1 < len ? win[j] + (pos - fl) * (win[j + 1] - win[j]) : win[j];
        CHECK(close(w.quantile(0.25), q, 1e-12));
      }
      if (!sorted) CHECK(std::isnan(w.median()));
    }
  }
  SUBCASE("min and max on ramps") {
    MStats w(4, false);
    for (int i = 0; i < 20; ++i) {
      w.push(i);
      CHECK(w.max() == i);
      CHECK(w.min() == std::max(0, i - 3));
    }
    for (int i = -1; i > -20; --i) {
      w.push(i);
      CHECK(w.min() == i);
      if (i <= -4) CHECK(w.max() == i + 3);
    }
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
  const auto ks = window(Window::kaiser, 9, false, 5.0), kp = window(Window::kaiser, 8, true, 5.0);
  CHECK(ks[0] == doctest::Approx(1 / 27.239871823604442).epsilon(1e-12)); // 1/I0(5)
  CHECK(ks[4] == doctest::Approx(1.0));
  for (std::size_t i = 0; i < 9; ++i) CHECK(ks[i] == doctest::Approx(ks[8 - i]).epsilon(1e-12));
  for (std::size_t i = 0; i < 8; ++i) CHECK(kp[i] == doctest::Approx(ks[i]).epsilon(1e-12)); // periodic n = symmetric n+1, truncated
  for (double w : window(Window::kaiser, 8, true, 0.0)) CHECK(w == doctest::Approx(1.0));
  CHECK_THROWS_AS(window(Window::kaiser, 8, true, -1.0), std::invalid_argument);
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

// ---------------------------------------------------------------- three-phase
namespace {
const double S3 = std::sqrt(3.0);
const double D120 = 2 * PI / 3;

// Runs a grid for `n` samples; fv(k, t, v[3]) and fi(k, t, i[3]) fill the sample.
template <class FV, class FI>
void run_grid(Grid &g, long n, FV fv, FI fi, double tstart = 0) {
  double v[3], i[3] = {0, 0, 0};
  for (long k = 0; k < n; ++k) {
    const double t = tstart + double(k) / g.config().fs;
    fv(t, v);
    fi(t, i);
    g.push(v, g.config().currents ? i : nullptr);
  }
}

GridConfig gcfg(double f0 = 50, bool cur = false) {
  GridConfig c;
  c.fs = 10000;
  c.f0 = f0;
  c.currents = cur;
  return c;
}
} // namespace

TEST_CASE("clarke/iclarke and park/ipark round trips and conventions") {
  for (bool pi : {false, true}) {
    const double a = 1.3, b = -0.4, c = 2.2, th = 0.77;
    auto x = clarke(a, b, c, pi);
    auto y = iclarke(x[0], x[1], x[2], pi);
    CHECK(close(y[0], a, 1e-12));
    CHECK(close(y[1], b, 1e-12));
    CHECK(close(y[2], c, 1e-12));
    auto d = park(a, b, c, th, pi);
    auto z = ipark(d[0], d[1], d[2], th, pi);
    CHECK(close(z[0], a, 1e-12));
    CHECK(close(z[1], b, 1e-12));
    CHECK(close(z[2], c, 1e-12));
  }
  // amplitude mode: balanced set of amplitude A -> vector length A, zero = 0
  const double A = 3.5;
  for (double th : {0.0, 0.4, 2.0, 5.0}) {
    auto x = clarke(A * std::cos(th), A * std::cos(th - D120), A * std::cos(th + D120));
    CHECK(close(std::hypot(x[0], x[1]), A, 1e-12));
    CHECK(std::abs(x[2]) < 1e-12);
    // power mode: length sqrt(3/2) A
    auto xp = clarke(A * std::cos(th), A * std::cos(th - D120), A * std::cos(th + D120), true);
    CHECK(close(std::hypot(xp[0], xp[1]), A * std::sqrt(1.5), 1e-12));
    // park with the same angle: d = A, q = 0
    auto d = park(A * std::cos(th), A * std::cos(th - D120), A * std::cos(th + D120), th);
    CHECK(close(d[0], A, 1e-12));
    CHECK(std::abs(d[1]) < 1e-12);
  }
  // pure zero-sequence
  auto x = clarke(2, 2, 2);
  CHECK(close(x[2], 2, 1e-12));
  CHECK(std::abs(x[0]) < 1e-12);
}

TEST_CASE("pq of balanced sinusoids is constant: p = 3 Vrms Irms cos phi, q = 3 Vrms Irms sin phi") {
  const double V = 230, I = 12, phi = 0.5;
  for (double th : {0.0, 0.9, 2.5, 4.1}) {
    double v[3], i[3];
    for (int k = 0; k < 3; ++k) {
      v[k] = V * std::sqrt(2.0) * std::cos(th - k * D120);
      i[k] = I * std::sqrt(2.0) * std::cos(th - phi - k * D120); // lagging
    }
    auto [p, q] = pq(v, i);
    CHECK(close(p, 3 * V * I * std::cos(phi), 1e-10));
    CHECK(close(q, 3 * V * I * std::sin(phi), 1e-10));
  }
}

TEST_CASE("Pll locks to 50.3 Hz with a 5% 5th harmonic") {
  const double fs = 10000, f = 50.3, A = 325;
  Pll pll(fs, 50, 20);
  const long n = long(fs);
  double sf = 0, sa = 0, sn = 0;
  long cnt = 0;
  for (long k = 0; k < n; ++k) {
    const double t = double(k) / fs;
    double v[3];
    for (int p = 0; p < 3; ++p)
      v[p] = A * (std::cos(2 * PI * f * t - p * D120) + 0.05 * std::cos(5 * (2 * PI * f * t - p * D120)));
    pll.push(v[0], v[1], v[2]);
    if (k >= n - 2000) { // average over the last 10 cycles (the instantaneous values ripple)
      sf += pll.freq(), sa += pll.amp(), sn += pll.amp_neg(), ++cnt;
    }
  }
  CHECK(std::abs(sf / cnt - f) < 1e-3);
  CHECK(std::abs(pll.freq() - f) < 2e-3); // freq() is cycle-averaged: no harmonic ripple
  CHECK(std::abs(sa / cnt - A) < 1e-3 * A);
  // amp and amp_neg are instantaneous: the negative-sequence 5th harmonic leaks ~0.85% into amp_neg
  CHECK(sn / cnt < 0.02 * sa / cnt);
}

TEST_CASE("Pll rejects bad arguments") {
  CHECK_THROWS_AS((Pll{400, 50, 20}), std::invalid_argument);  // fs < 10 f0
  CHECK_THROWS_AS((Pll{10000, 50, 50}), std::invalid_argument); // bw >= f0
  CHECK_THROWS_AS((Pll{10000, 50, 60}), std::invalid_argument);
  CHECK_NOTHROW((Pll{500, 50, 20}));
}

TEST_CASE("Grid balanced V+I with a 5th harmonic: per-cycle quantities") {
  const double f = 50.3, V1 = 230, I1 = 10, phi = PI / 6, w = 2 * PI * f;
  const double Vp = V1 * std::sqrt(2.0), Ip = I1 * std::sqrt(2.0);
  Grid g(gcfg(50, true));
  run_grid(
      g, 20000,
      [&](double t, double *v) {
        for (int p = 0; p < 3; ++p) {
          const double ph = w * t - p * D120;
          v[p] = Vp * (std::cos(ph) + 0.05 * std::cos(5 * ph));
        }
      },
      [&](double t, double *i) {
        for (int p = 0; p < 3; ++p) i[p] = Ip * std::cos(w * t - p * D120 - phi);
      });
  const GridResult &r = g.result();
  REQUIRE(r.cycles > 90);
  CHECK(std::abs(r.f - f) < 1e-4);
  CHECK(std::abs(r.rocof) < 0.05);
  CHECK(r.locked);
  CHECK(r.rotation == 1);
  const double vr = V1 * std::sqrt(1 + 0.05 * 0.05), ir = I1;
  const double angs[3] = {0, -120, 120};
  for (int p = 0; p < 3; ++p) {
    CHECK(close(r.vrms[p], vr, 1e-4));
    CHECK(close(r.vll[p], S3 * vr, 1e-4));
    CHECK(close(std::abs(r.v1[p]), V1, 1e-4));
    CHECK(std::abs(std::arg(r.v1[p]) * 180 / PI - angs[p]) < 0.05);
    CHECK(std::abs(r.vthd[p] - 5.0) < 1e-3);
    CHECK(close(r.vh[p][5], 0.05 * V1, 1e-4));
    CHECK(close(r.irms[p], ir, 1e-4));
    CHECK(close(r.p[p], V1 * I1 * std::cos(phi), 1e-4));
    CHECK(close(r.q[p], V1 * I1 * std::sin(phi), 1e-4));
    CHECK(close(r.s[p], vr * ir, 1e-4));
    CHECK(close(r.pf[p], V1 * std::cos(phi) / vr, 1e-4));
    CHECK(close(r.dpf[p], std::cos(phi), 1e-4));
  }
  CHECK(r.hwindows > 0);
  CHECK(close(r.ptot, 3 * V1 * I1 * std::cos(phi), 1e-4));
  CHECK(close(r.qtot, 3 * V1 * I1 * std::sin(phi), 1e-4));
  CHECK(close(r.stot, 3 * vr * ir, 1e-4));
  CHECK(close(r.pftot, V1 * std::cos(phi) / vr, 1e-4));
  CHECK(std::abs(r.vseq[2]) < 1e-3 * V1);
  CHECK(close(std::abs(r.vseq[1]), V1, 1e-4));
}

TEST_CASE("Grid unbalance: negative sequence matches symmetrical components") {
  const double V = 230, k = 0.9, w = 2 * PI * 50;
  Grid g(gcfg());
  run_grid(
      g, 10000,
      [&](double t, double *v) {
        for (int p = 0; p < 3; ++p)
          v[p] = (p == 0 ? k : 1.0) * V * std::sqrt(2.0) * std::cos(w * t - p * D120);
      },
      [](double, double *) {});
  const GridResult &r = g.result();
  // phasors (V, V e^-j120, V e^+j120) with a scaled by k: pos = V (k+2)/3, neg = V (k-1)/3, zero = same as neg magnitude
  CHECK(close(std::abs(r.vseq[1]), V * (k + 2) / 3, 1e-4));
  CHECK(close(std::abs(r.vseq[2]), V * (1 - k) / 3, 1e-3));
  CHECK(close(std::abs(r.vseq[0]), V * (1 - k) / 3, 1e-3));
}

TEST_CASE("Grid detects acb rotation") {
  const double V = 230, w = 2 * PI * 50;
  Grid g(gcfg());
  run_grid(
      g, 10000,
      [&](double t, double *v) {
        for (int p = 0; p < 3; ++p) v[p] = V * std::sqrt(2.0) * std::cos(w * t + p * D120);
      },
      [](double, double *) {});
  const GridResult &r = g.result();
  CHECK(r.rotation == -1);
  CHECK(std::abs(std::arg(r.v1[0])) * 180 / PI < 0.05);
  CHECK(std::abs(std::arg(r.v1[1]) * 180 / PI - 120) < 0.05);
  CHECK(std::abs(std::arg(r.v1[2]) * 180 / PI + 120) < 0.05);
  CHECK(close(r.vrms[1], V, 1e-4));
}

TEST_CASE("Grid events: sag, interruption, swell") {
  const double Vn = 230, w = 2 * PI * 50;
  auto run = [&](auto amp) { // amp(t, phase) -> multiplier of nominal
    GridConfig c = gcfg();
    c.vnom = Vn;
    Grid g(c);
    run_grid(
        g, 20000,
        [&](double t, double *v) {
          for (int p = 0; p < 3; ++p)
            v[p] = amp(t, p) * Vn * std::sqrt(2.0) * std::cos(w * t - p * D120);
        },
        [](double, double *) {});
    return g.events();
  };
  SUBCASE("sag") {
    auto ev = run([](double t, int p) { return (p == 0 && t >= 0.5 && t < 0.6) ? 0.5 : 1.0; });
    REQUIRE(ev.size() == 1);
    CHECK(ev[0].type == GridEvent::sag);
    CHECK(ev[0].phases == 1u);
    CHECK(std::abs(ev[0].extreme - 0.5) < 0.01);
    CHECK(std::abs(ev[0].duration - 0.1) < 0.02);
  }
  SUBCASE("interruption") {
    auto ev = run([](double t, int) { return (t >= 0.5 && t < 0.7) ? 0.0 : 1.0; });
    REQUIRE(ev.size() == 1);
    CHECK(ev[0].type == GridEvent::interruption);
    CHECK(ev[0].phases == 7u);
    CHECK(ev[0].extreme < 0.1);
  }
  SUBCASE("swell") {
    auto ev = run([](double t, int p) { return (p == 1 && t >= 0.5 && t < 0.6) ? 1.2 : 1.0; });
    REQUIRE(ev.size() == 1);
    CHECK(ev[0].type == GridEvent::swell);
    CHECK(ev[0].phases == 2u);
    CHECK(std::abs(ev[0].extreme - 1.2) < 0.01);
  }
}

TEST_CASE("Grid with explicit irregular-looking times equal to the sample clock matches no times") {
  const double V = 230, I = 5, w = 2 * PI * 50.2, fs = 10000;
  GridConfig c = gcfg(50, true);
  Grid a(c), b(c);
  for (long k = 0; k < 6000; ++k) {
    const double t = double(k) / fs;
    double v[3], i[3];
    for (int p = 0; p < 3; ++p) {
      v[p] = V * std::sqrt(2.0) * std::cos(w * t - p * D120);
      i[p] = I * std::sqrt(2.0) * std::cos(w * t - p * D120 - 0.3);
    }
    a.push(v, i);
    b.push(v, i, k * (1 / fs)); // explicit time, same clock
  }
  const GridResult &ra = a.result(), &rb = b.result();
  CHECK(ra.cycles == rb.cycles);
  CHECK(close(ra.f, rb.f, 1e-6));
  CHECK(close(ra.ptot, rb.ptot, 1e-6));
  CHECK(close(ra.vrms[0], rb.vrms[0], 1e-6));
}

TEST_CASE("Grid config validation") {
  auto bad = [](auto mod) {
    GridConfig c = gcfg();
    mod(c);
    CHECK_THROWS_AS(Grid{c}, std::invalid_argument);
  };
  CHECK_NOTHROW(Grid{gcfg()});
  bad([](GridConfig &c) { c.fs = 900; });          // fs < 20 f0
  bad([](GridConfig &c) { c.fs = NAN; });
  bad([](GridConfig &c) { c.harmonics = 64; });
  bad([](GridConfig &c) { c.harmonics = 0; });
  bad([](GridConfig &c) { c.harmonics = 63; c.fs = 6000; }); // 3150 >= fs/2
  bad([](GridConfig &c) { c.harmonics = 40; c.f0 = 60; c.fs = 4800; });   // 2400 >= fs/2
  bad([](GridConfig &c) { c.sag = 1.0; });
  bad([](GridConfig &c) { c.interruption = 0.95; });
}

TEST_CASE("Grid harmonic magnitudes are flat up to order 39 at a low sample rate") {
  const double f = 50.1, w = 2 * PI * f, A = 325;
  GridConfig c = gcfg();
  c.fs = 5000;
  c.harmonics = 40;
  Grid g(c);
  run_grid(
      g, 10000,
      [&](double t, double *v) {
        for (int p = 0; p < 3; ++p) {
          const double ph = w * t - p * D120;
          v[p] = A * std::cos(ph);
          for (int h = 3; h <= 39; h += 4) v[p] += 0.01 * A * std::cos(h * ph);
        }
      },
      [](double, double *) {});
  const GridResult &r = g.result();
  REQUIRE(r.hwindows > 0);
  for (int h = 3; h <= 39; h += 4) {
    INFO("h = " << h);
    CHECK(std::abs(r.vh[0][h] - 0.01 * A / std::sqrt(2.0)) < 0.01 * 0.01 * A / std::sqrt(2.0));
  }
}

TEST_CASE("Lms converges to FIR taps; constructor errors") {
  const double h[3] = {0.5, -0.3, 0.2};
  std::mt19937 g(5);
  std::normal_distribution<double> nd;
  Lms f(3, 0.5, true);
  double phi[3] = {0, 0, 0};
  for (int k = 0; k < 3000; ++k) {
    phi[2] = phi[1], phi[1] = phi[0], phi[0] = nd(g);
    f.push(phi, h[0] * phi[0] + h[1] * phi[1] + h[2] * phi[2]);
  }
  for (int i = 0; i < 3; ++i) CHECK(std::abs(f.weights()[i] - h[i]) < 1e-3);
  CHECK_THROWS_AS(Lms(3, 2.0, true), std::invalid_argument);
  CHECK_THROWS_AS(Lms(0), std::invalid_argument);
}

#ifdef SIGLUA_HAS_EIGEN
namespace {
Mat M(std::initializer_list<std::initializer_list<double>> r) {
  Mat m(r.size(), r.begin()->size());
  int i = 0;
  for (auto &row : r) { int j = 0; for (double v : row) m(i, j++) = v; ++i; }
  return m;
}
} // namespace

TEST_CASE("Kalman scalar random walk reaches steady-state variance") {
  const double q = 0.3, r = 0.7;
  Kalman k(M({{1}}), M({{1}}), M({{q}}), M({{r}}));
  for (int i = 0; i < 500; ++i) { k.predict(); const double z = 0.1; k.update(&z); }
  const double Pm = (q + std::sqrt(q * q + 4 * q * r)) / 2;
  CHECK(std::abs(k.cov()(0, 0) - Pm * r / (Pm + r)) < 1e-9);
}

TEST_CASE("Kalman Q=0 constant estimation") {
  const double p0 = 4, r = 2;
  Kalman k(M({{1}}), M({{1}}), M({{0}}), M({{r}}), Vec::Zero(1), M({{p0}}));
  const int N = 20;
  double sum = 0;
  for (int i = 0; i < N; ++i) {
    const double z = 1.0 + 0.1 * i;
    sum += z;
    k.predict();
    k.update(&z);
  }
  const double P = 1 / (1 / p0 + N / r);
  CHECK(std::abs(k.cov()(0, 0) - P) < 1e-12);
  CHECK(std::abs(k.state()[0] - P * sum / r) < 1e-12); // prior mean 0: weighted mean
}

TEST_CASE("Kalman constant velocity: consistent estimate and NIS") {
  const double dt = 0.1, q = 0.05, r = 0.5;
  Mat F = Mat::Identity(4, 4);
  F(0, 2) = F(1, 3) = dt;
  Mat H = Mat::Zero(2, 4);
  H(0, 0) = H(1, 1) = 1;
  Mat Q = q * Mat::Identity(4, 4), R = r * Mat::Identity(2, 2);
  Kalman k(F, H, Q, R);
  std::mt19937 g(11);
  std::normal_distribution<double> nd;
  Vec x = Vec::Zero(4);
  x[2] = 1.0, x[3] = -0.5;
  double nis = 0;
  const int N = 4000;
  for (int i = 0; i < N; ++i) {
    Vec w(4);
    for (int j = 0; j < 4; ++j) w[j] = std::sqrt(q) * nd(g);
    x = F * x + w;
    double z[2] = {x[0] + std::sqrt(r) * nd(g), x[1] + std::sqrt(r) * nd(g)};
    k.predict();
    k.update(z);
    nis += k.nis();
  }
  CHECK(std::abs(k.state()[2] - x[2]) < 3 * std::sqrt(k.cov()(2, 2)));
  CHECK(std::abs(k.state()[3] - x[3]) < 3 * std::sqrt(k.cov()(3, 3)));
  CHECK(std::abs(nis / N - 2) < 0.4);
}

TEST_CASE("Kalman control input") {
  Kalman k(M({{1}}), M({{1}}), M({{1e-12}}), M({{1}}), Vec::Zero(1), M({{1}}), M({{1}}));
  const double u = 1;
  for (int i = 1; i <= 5; ++i) { k.predict(&u); CHECK(std::abs(k.state()[0] - i) < 1e-9); }
}

TEST_CASE("Kalman errors") {
  CHECK_THROWS_AS(Kalman(Mat::Identity(2, 3), Mat::Identity(1, 2), Mat::Identity(2, 2), M({{1}})), std::invalid_argument);
  CHECK_THROWS_AS(Kalman(Mat::Identity(2, 2), Mat::Identity(1, 3), Mat::Identity(2, 2), M({{1}})), std::invalid_argument);
  CHECK_THROWS_AS(Kalman(Mat::Identity(2, 2), Mat::Identity(1, 2), Mat::Identity(3, 3), M({{1}})), std::invalid_argument);
  CHECK_THROWS_AS(Kalman(Mat::Identity(2, 2), Mat::Identity(1, 2), Mat::Identity(2, 2), Mat::Identity(2, 2)), std::invalid_argument);
  Kalman k(M({{1}}), M({{1}}), M({{0}}), M({{0}}), Vec::Zero(1), M({{0}}));
  const double z = 1;
  k.predict();
  CHECK_THROWS_AS(k.update(&z), std::runtime_error);
}

TEST_CASE("Rls identifies FIR exactly and tracks changes") {
  std::mt19937 g(3);
  std::normal_distribution<double> nd;
  auto run = [&](double lambda, const double *h1, const double *h2, int n1, int n2, Rls &f) {
    double phi[3] = {0, 0, 0};
    for (int k = 0; k < n1 + n2; ++k) {
      const double *h = k < n1 ? h1 : h2;
      phi[2] = phi[1], phi[1] = phi[0], phi[0] = nd(g);
      f.push(phi, h[0] * phi[0] + h[1] * phi[1] + h[2] * phi[2]);
    }
    (void)lambda;
  };
  const double a[3] = {0.5, -0.3, 0.2}, b[3] = {-0.2, 0.4, 0.1};
  Rls f1(3, 1.0, 1e8);
  run(1.0, a, a, 200, 0, f1);
  for (int i = 0; i < 3; ++i) CHECK(std::abs(f1.weights()[i] - a[i]) < 1e-6);
  Rls f2(3, 0.95, 1e8);
  run(0.95, a, b, 200, 300, f2);
  for (int i = 0; i < 3; ++i) CHECK(std::abs(f2.weights()[i] - b[i]) < 1e-6);
}

TEST_CASE("polyfit recovers a cubic; errors") {
  std::vector<double> x, y;
  for (int i = 0; i < 20; ++i) {
    const double t = -2 + 0.2 * i;
    x.push_back(t);
    y.push_back(1 - 2 * t + 0.5 * t * t + 0.25 * t * t * t);
  }
  const auto c = polyfit(x.data(), y.data(), x.size(), 3);
  const double e[4] = {1, -2, 0.5, 0.25};
  for (int i = 0; i < 4; ++i) CHECK(std::abs(c[i] - e[i]) < 1e-9);
  CHECK_THROWS_AS(polyfit(x.data(), y.data(), 3, 3), std::invalid_argument);
  CHECK_THROWS_AS(polyfit(x.data(), y.data(), 3, -1), std::invalid_argument);
}
TEST_CASE("Rls keeps P symmetric and bounded with forgetting") {
  // Rounding asymmetry in P grows by 1/lambda per step unless removed.
  std::mt19937 g(1);
  std::normal_distribution<double> nd;
  Rls f(4, 0.98, 100);
  double phi[4] = {0, 0, 0, 0};
  for (int k = 0; k < 6000; ++k) {
    phi[3] = phi[2], phi[2] = phi[1], phi[1] = phi[0], phi[0] = nd(g);
    f.push(phi, 0.5 * phi[0] - 0.3 * phi[1] + 0.2 * phi[2] + 0.1 * phi[3] + 0.01 * nd(g));
  }
  const Mat &P = f.cov();
  CHECK((P - P.transpose()).cwiseAbs().maxCoeff() == 0.0);
  CHECK(P.cwiseAbs().maxCoeff() < 1.0);
  CHECK(std::abs(f.weights()(0) - 0.5) < 0.01);
}

#endif
