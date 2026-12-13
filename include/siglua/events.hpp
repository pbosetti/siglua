#pragma once
// Event detection: peaks and valleys, thresholds with hysteresis, crossings.

#include "siglua/time.hpp"

#include <cmath>
#include <cstddef>

namespace siglua {

/// Streaming peak/valley detector (Billauer's peakdet): a maximum is confirmed
/// once the signal falls `delta` below it, a minimum once it rises `delta`
/// above it. push returns +1 when a peak is confirmed, -1 for a valley, else
/// 0; the confirmed extremum (time and value) is in the getters. `period` is
/// the sample step when no time is given.
class Peaks {
public:
  explicit Peaks(double delta, double period = 1);
  double push(double x, double t = NAN);
  double peak() const { return _peak; }
  double peak_t() const { return _peak_t; }
  double valley() const { return _valley; }
  double valley_t() const { return _valley_t; }

private:
  double _delta, _mx = -INFINITY, _mxt = NAN, _mn = INFINITY, _mnt = NAN;
  double _peak = NAN, _peak_t = NAN, _valley = NAN, _valley_t = NAN;
  bool _seek_max = true;
  Clock _clk;
};

/// Schmitt trigger: the state goes to 1 when x > hi and back to 0 when x < lo
/// (lo <= hi). The first sample sets the state from (lo + hi) / 2, with no
/// edge. push returns the state. On an edge, t() is the crossing time of the
/// threshold, interpolated between samples, and freq() is 1 / (time between
/// the last two rising edges). With lo = hi = level it is a level-crossing
/// detector.
class Schmitt {
public:
  Schmitt(double lo, double hi, double period = 1);
  double push(double x, double t = NAN);
  double state() const { return _state < 0 ? NAN : _state; }
  double edge() const { return _edge; } ///< +1 rising, -1 falling, 0 none (last push)
  double count() const { return double(_count); } ///< edges so far
  double t() const { return _tc; }
  double freq() const { return _freq; }

private:
  double _lo, _hi, _state = -1, _edge = 0, _xp = NAN;
  double _tc = NAN, _trise = NAN, _freq = NAN;
  std::size_t _count = 0;
  Clock _clk;
};

} // namespace siglua
