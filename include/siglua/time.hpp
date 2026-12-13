#pragma once
// Time handling: ISO 8601 parsing, sample clocks, rate estimation, resampling.

#include <cmath>
#include <cstddef>
#include <optional>
#include <vector>

namespace siglua {

/// ISO 8601 date-time (`2024-06-01T12:34:56.789Z`, `+02:00`/`+0200` offsets,
/// `T`, `t` or space separator, no zone = UTC) to UTC seconds since the epoch.
/// Same rules as the MADS dashboard's parse_iso8601.
std::optional<double> parse_iso8601(const char *s);

/// Resolves sample times: `tick(t)` takes the given time, or, when it is NaN,
/// the previous one plus `period` (0 for the first sample). `dt` is the step
/// from the previous sample (NaN on the first).
struct Clock {
  double period = 1;
  double t = NAN, dt = NAN;
  double tick(double tin) {
    const double tn = !std::isnan(tin) ? tin : std::isnan(t) ? 0 : t + period;
    dt = std::isnan(t) ? NAN : tn - t;
    t = tn;
    return tn;
  }
};

/// Sample-rate estimate from timestamps: exponentially weighted mean and
/// standard deviation of the period. Non-increasing times are ignored.
class Rate {
public:
  explicit Rate(double alpha = 0.05);
  double push(double t); ///< returns fs()
  double fs() const { return _n ? 1 / _m : NAN; }
  double dt() const { return _n ? _m : NAN; }
  double jitter() const { return _n ? std::sqrt(_v) : NAN; } ///< std of dt
  double count() const { return double(_n); }
  double alpha() const { return _a; }

private:
  double _a, _t = NAN, _m = 0, _v = 0;
  std::size_t _n = 0;
};

/// Resampling of a multichannel signal to the uniform grid k/fs.
class Resampler {
public:
  /// `linear`: linear interpolation, else zero-order hold. A gap longer than
  /// `maxgap` samples restarts the grid at the new sample (no flood of output).
  Resampler(double fs, bool linear = true, double maxgap = 1000);
  /// Appends to `ts` the grid times in (previous t, t] and to `xs` the `n`
  /// channel values at each. Samples with t not after the previous are dropped.
  /// A change of `n` restarts.
  void push(double t, const double *x, std::size_t n, std::vector<double> &ts,
            std::vector<double> &xs);
  void reset() { _tp = NAN; }

private:
  void emit(double tg, double t, const double *x, std::size_t n,
            std::vector<double> &ts, std::vector<double> &xs) const;
  double _fs, _maxgap;
  bool _lin;
  double _tp = NAN;
  long long _k = 0;
  std::vector<double> _xp;
};

} // namespace siglua
