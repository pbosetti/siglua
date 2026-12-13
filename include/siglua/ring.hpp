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

} // namespace siglua
