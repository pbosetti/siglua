#pragma once
// Fixed-size sliding window kept both in arrival order and sorted.

#include <algorithm>
#include <cstddef>
#include <vector>

namespace siglua {

/// The last `n` samples, in arrival order (ring) and sorted, for order
/// statistics (min, max, median, quantiles). push() is O(n) by memmove, which
/// for n up to a few thousand is faster than tree-based structures.
/// Inputs must not be NaN (the Lua bindings reject NaN).
class SortedWindow {
public:
  explicit SortedWindow(std::size_t n) : _ring(n) { _sorted.reserve(n); }

  void push(double x) {
    if (full())
      _sorted.erase(std::lower_bound(_sorted.begin(), _sorted.end(), _ring[_head]));
    _sorted.insert(std::upper_bound(_sorted.begin(), _sorted.end(), x), x);
    _ring[_head] = x;
    _head = (_head + 1) % _ring.size();
  }
  std::size_t size() const { return _sorted.size(); }
  std::size_t capacity() const { return _ring.size(); }
  bool full() const { return _sorted.size() == _ring.size(); }
  /// The sample that the next push() drops (valid when full()).
  double oldest() const { return _ring[_head]; }
  double min() const { return _sorted.front(); }
  double max() const { return _sorted.back(); }
  double median() const { return quantile(0.5); }
  /// Linear interpolation between order statistics, q in [0, 1].
  double quantile(double q) const {
    const double pos = q * double(size() - 1);
    const std::size_t i = std::size_t(pos);
    if (i + 1 >= size())
      return _sorted.back();
    return _sorted[i] + (pos - double(i)) * (_sorted[i + 1] - _sorted[i]);
  }
  /// Samples in sorted order (size() of them).
  const std::vector<double> &sorted() const { return _sorted; }
  /// Samples in ring order (oldest first only when full).
  const std::vector<double> &ring() const { return _ring; }

private:
  std::vector<double> _ring, _sorted;
  std::size_t _head = 0;
};

/// Minimum (or maximum, with Max) of the last `n` pushed values, O(1)
/// amortised per push: a monotonic queue in a fixed buffer (no allocation
/// after construction). Inputs must not be NaN.
template <bool Max> class WindowExtreme {
public:
  explicit WindowExtreme(std::size_t n) : _q(n) {}
  void push(double x) {
    const std::size_t n = _q.size();
    if (_len && _q[_first].seq + n <= _seq) // the front left the window
      _first = (_first + 1) % n, --_len;
    while (_len && !(Max ? back().v > x : back().v < x)) // dominated by x
      --_len;
    _q[(_first + _len++) % n] = {x, _seq++};
  }
  double value() const { return _q[_first].v; } ///< valid after a push

private:
  struct Item {
    double v;
    std::size_t seq;
  };
  Item &back() { return _q[(_first + _len - 1) % _q.size()]; }
  std::vector<Item> _q;
  std::size_t _first = 0, _len = 0, _seq = 0;
};

} // namespace siglua
