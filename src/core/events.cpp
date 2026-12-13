#include "siglua/events.hpp"

#include <stdexcept>

namespace siglua {

Peaks::Peaks(double delta, double period) : _delta(delta) {
  if (!(delta > 0))
    throw std::invalid_argument("peaks: delta must be positive");
  _clk.period = period;
}

double Peaks::push(double x, double t) {
  t = _clk.tick(t);
  if (x > _mx)
    _mx = x, _mxt = t;
  if (x < _mn)
    _mn = x, _mnt = t;
  if (_seek_max && x < _mx - _delta) {
    _peak = _mx, _peak_t = _mxt;
    _mn = x, _mnt = t;
    _seek_max = false;
    return 1;
  }
  if (!_seek_max && x > _mn + _delta) {
    _valley = _mn, _valley_t = _mnt;
    _mx = x, _mxt = t;
    _seek_max = true;
    return -1;
  }
  return 0;
}

Schmitt::Schmitt(double lo, double hi, double period) : _lo(lo), _hi(hi) {
  if (!(lo <= hi))
    throw std::invalid_argument("schmitt: need lo <= hi");
  _clk.period = period;
}

double Schmitt::push(double x, double t) {
  const double tp = _clk.t;
  t = _clk.tick(t);
  _edge = 0;
  if (_state < 0) {
    _state = x > (_lo + _hi) / 2 ? 1 : 0;
  } else if ((_state == 0 && x > _hi) || (_state == 1 && x < _lo)) {
    const double level = _state == 0 ? _hi : _lo;
    _state = 1 - _state;
    _edge = _state ? 1 : -1;
    ++_count;
    _tc = x != _xp ? tp + (t - tp) * (level - _xp) / (x - _xp) : t;
    if (_edge > 0) {
      if (!std::isnan(_trise) && _tc > _trise)
        _freq = 1 / (_tc - _trise);
      _trise = _tc;
    }
  }
  _xp = x;
  return _state;
}

} // namespace siglua
