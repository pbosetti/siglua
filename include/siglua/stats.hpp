#pragma once
// Running statistics. Each class handles one channel; push(x, t) returns the
// main output (documented per class). `t` is ignored unless stated.

#include "siglua/ring.hpp"
#include "siglua/time.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace siglua {

/// Two-sided p-value of Student's t statistic `t` with `df` degrees of freedom.
double student_t_p2(double t, double df);
/// Regularised incomplete beta function I_x(a, b).
double betai(double a, double b, double x);

/// Cumulative statistics (Welford, higher moments by Pébay). push returns the mean.
class Stats {
public:
  double push(double x, double = NAN);
  double count() const { return _n; }
  double mean() const { return _n ? _mean : NAN; }
  double var() const { return _n > 1 ? _m2 / (_n - 1) : NAN; } ///< sample variance
  double stdev() const { return std::sqrt(var()); }
  double min() const { return _n ? _min : NAN; }
  double max() const { return _n ? _max : NAN; }
  double skew() const; ///< population skewness g1
  double kurt() const; ///< population excess kurtosis g2
  double rms() const { return _n ? std::sqrt(_mean * _mean + _m2 / _n) : NAN; }

private:
  double _n = 0, _mean = 0, _m2 = 0, _m3 = 0, _m4 = 0;
  double _min = INFINITY, _max = -INFINITY;
};

/// Exponentially weighted mean and variance. Either a fixed `alpha` in (0, 1],
/// or a time constant `tau` (seconds, alpha = 1 - exp(-dt/tau) from the sample
/// times; `period` is dt when no time is given). push returns the mean.
class Ewma {
public:
  explicit Ewma(double alpha, double tau = NAN, double period = 1);
  double push(double x, double t = NAN);
  double mean() const { return _n ? _mean : NAN; }
  double var() const { return _n ? _var : NAN; }
  double stdev() const { return std::sqrt(var()); }

private:
  double _alpha, _tau;
  Clock _clk;
  double _mean = 0, _var = 0;
  std::size_t _n = 0;
};

/// Statistics over the last `n` samples (fewer until full). push returns the
/// mean and is O(1) (moments from power sums about a shift, recomputed every
/// n samples; min/max by monotonic queues). With `sorted`, the window is also
/// kept sorted for median() and quantile(), at O(n) per push; without, those
/// return NaN.
class MStats {
public:
  explicit MStats(std::size_t n, bool sorted = true);
  double push(double x, double = NAN);
  double count() const { return double(_k); }
  double mean() const { return _k ? _c + _s1 / double(_k) : NAN; }
  double var() const;
  double stdev() const { return std::sqrt(var()); }
  double rms() const;
  double min() const { return _k ? _lo.value() : NAN; }
  double max() const { return _k ? _hi.value() : NAN; }
  double skew() const; ///< population skewness g1 of the window
  double kurt() const; ///< population excess kurtosis g2 of the window
  bool sorted() const { return _sorted; }
  double median() const { return quantile(0.5); }
  /// Linear interpolation between order statistics, q in [0, 1].
  double quantile(double q) const { return _sorted && _k ? _sw.quantile(q) : NAN; }

private:
  void recompute();
  double m2() const; ///< central sums of the window
  std::vector<double> _ring;
  WindowExtreme<false> _lo;
  WindowExtreme<true> _hi;
  SortedWindow _sw; // capacity 1 unless sorted
  bool _sorted;
  std::size_t _head = 0, _k = 0, _since = 0;
  double _c = 0, _s1 = 0, _s2 = 0, _s3 = 0, _s4 = 0; // sums of (x - _c)^p
};

/// Drift detector after pbosetti/recurstats: running mean and standard
/// deviation plus a ring buffer of the last 2^bufpow samples. push returns the
/// p-value of Student's t-test of the buffer mean against the running mean
/// (0.5 until the running stats hold more than two buffers). A small p means
/// the signal moved: drifted() is p < alpha, and with auto_reset the running
/// stats restart from the last sample, as recurstats' rs_reset.
class Drift {
public:
  explicit Drift(unsigned bufpow = 4, double alpha = 0.01, bool auto_reset = false);
  double push(double x, double = NAN);
  void restart(); ///< rs_reset: mean = last sample, count = 1, p = 0.5
  double count() const { return double(_n); }
  double mean() const { return _n ? _mean : NAN; }
  double stdev() const { return _n > 1 ? std::sqrt(_m2 / double(_n - 1)) : NAN; }
  double p() const { return _p; }
  double drifted() const { return _p < _alpha ? 1 : 0; }

private:
  std::vector<double> _buf;
  std::size_t _head = 0, _n = 0;
  double _alpha, _mean = 0, _m2 = 0, _p = 0.5, _last = NAN;
  bool _auto;
};

/// Two-sided CUSUM change detector. With `target` NaN, the target is the
/// mean of the first `warmup` samples. push returns +1 when the upper sum
/// exceeds h (the mean rose), -1 when the lower does, else 0; an alarm
/// zeroes both sums.
class Cusum {
public:
  Cusum(double target, double k, double h, std::size_t warmup = 20);
  double push(double x, double = NAN);
  double pos() const { return _pos; }
  double neg() const { return _neg; }
  double target() const { return _target; }

private:
  double _target, _k, _h, _acc = 0, _pos = 0, _neg = 0;
  std::size_t _warmup, _nw = 0;
};

/// Running mean vector and covariance/correlation of a d-dimensional
/// sample (Welford co-moments). A change of d restarts.
class Cov {
public:
  void push(const double *x, std::size_t d);
  std::size_t dim() const { return _d; }
  double count() const { return _n; }
  double mean(std::size_t i) const { return _n ? _mean[i] : NAN; }
  double cov(std::size_t i, std::size_t j) const {
    return _n > 1 ? _c[i * _d + j] / (_n - 1) : NAN;
  }
  double corr(std::size_t i, std::size_t j) const {
    return _c[i * _d + j] / std::sqrt(_c[i * _d + i] * _c[j * _d + j]);
  }
  void reset() { _d = 0, _n = 0; }

private:
  std::size_t _d = 0;
  double _n = 0;
  std::vector<double> _mean, _c, _dx;
};

} // namespace siglua
