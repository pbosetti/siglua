#pragma once
// Three-phase systems: reference-frame transforms, instantaneous power, a
// DSOGI-PLL, and a power-quality analyser (RMS, phasors, symmetrical
// components, harmonics, power, sag/swell/interruption events).

#include "siglua/spectral.hpp"
#include "siglua/time.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <utility>
#include <vector>

namespace siglua {

/// Clarke transform abc -> {alpha, beta, zero}. Amplitude-invariant (a
/// balanced set of amplitude A gives an alpha-beta vector of length A) or
/// power-invariant (orthonormal).
std::array<double, 3> clarke(double a, double b, double c, bool power_invariant = false);
std::array<double, 3> iclarke(double alpha, double beta, double zero,
                              bool power_invariant = false);
/// Park transform abc -> {d, q, zero} in the frame at angle theta: for
/// va = A cos(theta) (balanced, abc rotation) d = A and q = 0.
std::array<double, 3> park(double a, double b, double c, double theta,
                           bool power_invariant = false);
std::array<double, 3> ipark(double d, double q, double zero, double theta,
                            bool power_invariant = false);
/// Instantaneous active and reactive power of v[3], i[3] (Akagi's p-q
/// theory): p = sum v i, q = ((vb-vc) ia + (vc-va) ib + (va-vb) ic) / sqrt(3).
std::pair<double, double> pq(const double *v, const double *i);

/// DSOGI-PLL: two second-order generalised integrators (Tustin, prewarped,
/// tuned to the tracked frequency) extract the positive sequence of the
/// alpha-beta voltage, and a synchronous-reference-frame PLL (PI loop with
/// natural frequency `bw` Hz, damping 0.707, amplitude-normalised) locks to
/// it. Robust to unbalance and harmonics.
class Pll {
public:
  Pll(double fs, double f0 = 50, double bw = 20);
  void push(double va, double vb, double vc);
  double theta() const { return _cur; } ///< phase at the last sample, [0, 2 pi)
  double step() const { return _step; } ///< phase advance since the previous sample
  /// Frequency, Hz, averaged over the last nominal cycle (round(fs / f0)
  /// samples): the average removes the loop's harmonic ripple.
  double freq() const;
  double amp() const { return _amp; }   ///< positive-sequence peak amplitude
  double amp_neg() const { return _amp_neg; } ///< negative-sequence peak amplitude
  /// Freezes the frequency (no phase-error feedback), e.g. on loss of voltage.
  void hold(bool h) { _hold = h; }
  /// Holds at frequency f (Hz), e.g. the last good one: on a sudden loss of
  /// voltage the SOGIs ring down below the line frequency before hold() can
  /// be detected.
  void freeze(double f);

private:
  struct Sogi {
    double x1 = 0, x2 = 0, d1 = 0, d2 = 0, q1 = 0, q2 = 0;
    void step(double x, double xw, double &d, double &q);
  };
  double _T, _w0, _kp, _ki, _w, _integ = 0;
  double _theta = 0, _cur = 0, _step = 0, _amp = 0, _amp_neg = 0;
  bool _hold = false;
  Sogi _sa, _sb;
  std::vector<double> _ring; // loop frequency (rad/s) over the last nominal cycle
  std::size_t _ri = 0;
  double _rsum = 0;
};

struct GridConfig {
  double fs = NAN;        ///< sample rate, Hz (required, >= 20 f0)
  double f0 = 50;         ///< nominal frequency
  double vnom = NAN;      ///< nominal phase-to-neutral RMS voltage; enables events
  bool currents = false;  ///< samples carry ia, ib, ic after va, vb, vc
  int harmonics = 40;     ///< highest harmonic order, 1..63, below fs / 2
  int hwin = 0;           ///< cycles per harmonic window; 0: 200 ms (10 at 50 Hz)
  double bw = 20;         ///< PLL natural frequency, Hz
  double sag = 0.9, swell = 1.1, interruption = 0.1, hyst = 0.02; ///< of vnom
};

struct GridEvent {
  enum Type { sag, swell, interruption } type;
  double t, duration;
  double extreme;  ///< residual (sag, interruption) or peak (swell) Urms(1/2) / vnom
  unsigned phases; ///< bit 0: a, 1: b, 2: c crossed the threshold
};

/// Per-cycle results. Phasors are RMS, angles relative to the positive
/// sequence of phase a (the PLL reference). Phase labels are those of the
/// input even when the rotation is acb (see rotation).
struct GridResult {
  static constexpr int kMaxH = 64;
  double t = NAN, f = NAN, rocof = NAN; ///< t: end of the cycle
  bool locked = false;
  int rotation = 1;       ///< +1 abc, -1 acb (b and c swapped internally)
  std::size_t cycles = 0; ///< complete cycles analysed
  std::array<double, 3> vrms{}, vll{}, vthd{}, urms_half{}; ///< vll: ab, bc, ca; vthd in percent
  std::array<cplx, 3> v1{}, vseq{}; ///< vseq: zero, positive, negative (of the actual rotation)
  std::array<double, 3> irms{}, ithd{};
  std::array<cplx, 3> i1{}, iseq{};
  std::array<double, 3> p{}, q{}, s{}, pf{}, dpf{}; ///< q: fundamental reactive power
  double ptot = NAN, qtot = NAN, stot = NAN, pftot = NAN;
  std::size_t hwindows = 0; ///< harmonic windows completed
  double vh[3][kMaxH]{}, ih[3][kMaxH]{}; ///< RMS of harmonic h (h = 1: fundamental) over the last window of hwin consecutive locked cycles
};

/// Three-phase power-quality analyser. The PLL phase drives a synchronous
/// resampling (Catmull-Rom) of every channel at kM points per cycle, so each
/// cycle is analysed with an exact-period window: RMS, line-to-line RMS,
/// fundamental phasors (FFT), symmetrical components, power (with currents),
/// harmonics averaged over hwin cycles, and the half-cycle refreshed
/// one-cycle RMS Urms(1/2) of IEC 61000-4-30 that drives the polyphase
/// sag/swell/interruption detection (when vnom is set).
class Grid {
public:
  static constexpr int kM = 128;
  explicit Grid(const GridConfig &c);
  /// One sample: v[3] and, with currents, i[3]. t: its time (NaN: the sample
  /// clock, 1/fs per sample). True when a cycle was completed.
  bool push(const double *v, const double *i, double t = NAN);
  const GridResult &result() const { return _r; }
  /// Completed events not yet taken; the caller clears it.
  std::vector<GridEvent> &events() { return _events; }
  const GridConfig &config() const { return _c; }
  /// Back to the state after construction (events and clock included).
  void reset();
  double pll_freq() const { return _pll.freq(); }

private:
  struct Hist {
    double x[6], phi, t;
  };
  void restart(); // all but the configuration and the event list
  bool finish_cycle(double tend);
  void half_cycle(double t);
  void events_update(double t);
  int nch() const { return _c.currents ? 6 : 3; }

  GridConfig _c;
  Pll _pll;
  Clock _clk;
  Fft _fft;
  GridResult _r;
  std::vector<GridEvent> _events;
  Hist _h[4];
  int _hn = 0, _m = -1; // _m < 0: first interval not yet seen
  long _npts = 0;       // resampled points stored since restart
  // Resampling phase: advances at the cycle-averaged PLL frequency (no
  // harmonic ripple), pulled slowly towards the PLL phase.
  double _phase = 0;
  bool _partial = true, _swap = false, _hold = false;
  double _aref = 0, _tstart = NAN, _fgood = NAN;
  long _negcount = 0;
  double _buf[6][kM]{};
  double _hacc[6][GridResult::kMaxH]{};
  int _hcount = 0;
  double _fring[6]{}, _tring[6]{};
  std::size_t _fn = 0;
  std::array<cplx, kM> _work{};
  // event state
  bool _in_sag = false, _in_swell = false, _sag_int = false;
  double _sag_t = NAN, _sag_min = 0, _swell_t = NAN, _swell_max = 0;
  unsigned _sag_ph = 0, _swell_ph = 0;

};

} // namespace siglua
