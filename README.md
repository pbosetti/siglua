# siglua

siglua is a C++20 realtime signal-processing library with Lua 5.4 bindings. It
extends the Lua scripting of the [MADS dashboard](https://github.com/mads-net/mads_dashboard):
dashboard scripts run under a budget of about a million Lua instructions per
call, and every siglua call is a single C call. The core (`include/siglua/`) is
usable directly from C++.

It provides running statistics, drift and change detection, IIR/FIR filters,
FFT, STFT, Welch PSD, Goertzel, event detection (peaks, Schmitt, zero crossing)
and time utilities.

## Build

```sh
cmake -S . -B build -G Ninja && cmake --build build && ctest --test-dir build
```

| Option | Default | Meaning |
|--------|---------|---------|
| `SIGLUA_BUILD_TESTS` | ON at top level | Build `siglua_tests` |
| `SIGLUA_BUILD_MODULE` | ON at top level, never on Windows | Build `siglua.so` for `require "siglua"` in a stock Lua 5.4 or 5.5 |
| `SIGLUA_WITH_EIGEN` | ON | Build the Eigen-backed functions (matrices, `kalman`, `rls`, `polyfit`). Eigen 3.4 is found with `find_package` or fetched (header only). OFF drops them; `lms` and `polyval` stay |
| `SIGLUA_LUA_TARGET` | empty | An existing Lua 5.4 library target to bind to (e.g. the dashboard's `dash_lua`). Empty: fetch Lua 5.4.7 |
| `SIGLUA_MODULE_LUA_INCLUDE` | empty | Headers of the Lua that will load `siglua.so`, e.g. `/opt/homebrew/include/lua5.5` for a Homebrew Lua 5.5 (the module must match its interpreter's version). Empty: the bound Lua's (5.4.7) |

| Target | What |
|--------|------|
| `siglua` | C++ core, static |
| `siglua_lua` | Lua bindings, static; exports `extern "C" int luaopen_siglua(lua_State*)`, declared in `include/siglua/siglua.h` |
| `siglua_module` | the `siglua.so` Lua module |
| `siglua_run` | test host: `siglua_run file.lua` (global `sig`, standard libs open) |
| `siglua_tests` | unit tests |

In a stock Lua 5.4: `local sig = require "siglua"` (put `siglua.so` on `package.cpath`).

## Conventions

- Objects: `obj = sig.<ctor>{options}` (the table may be omitted when no option
  is required). `obj:push(x [, t])` returns the output; `obj:reset()` restores
  the fresh state; getters are methods: `obj:mean()`.
- `x` is a number, an array of numbers, or a matrix (array of equal-length
  arrays). Each element is an independent channel. The output of `push` and of
  every getter has the shape of the input. Getters return nil before the first
  push. A change of shape restarts the object. Errors are raised for NaN, empty
  tables, ragged matrices and non-numbers.
- `t` is optional: seconds, or an ISO 8601 string (`"2024-06-01T12:34:56.5Z"`,
  `+02:00` offsets, no zone = UTC). Without it the object's clock advances by
  1/`fs` (option `fs`, default 1) from 0. Only time-aware objects use `t`: ewma
  (tau mode), lowpass/highpass, deriv, integ, peaks, schmitt/zerocross,
  resample, rate.
- Bad options raise Lua errors (e.g. `butter: order must be 1..16`).
- NaN outputs are possible (var with 1 sample, goertzel before the first block):
  test with `v ~= v`.

## Running statistics

| Constructor | push returns | getters / methods |
|---|---|---|
| `sig.stats()` | mean | count, mean, var (sample, n-1), std, min, max, skew (population g1), kurt (population excess g2), rms |
| `sig.stats{n=, p=}` | mean of last n (fewer until full) | as `sig.stats()` over the window, O(1) per push; with p (a fraction or a non-empty array) also median, quantile (shaped as `sig.quantile`), O(n) per push |
| `sig.ewma{alpha=0.1}` or `{tau=s, fs=1}` | EW mean | mean, var, std |
| `sig.mstats{n=, p=0.5}` (alias `sig.movavg`) | mean of last n (fewer until full) | `sig.stats{n=, p=}` with p defaulting to 0.5 |
| `sig.quantile{n=, p=}` | quantile(s) of last n (fewer until full), p a fraction in [0,1] (same shape as x) or an array of fractions (array of results, one per fraction); linear interpolation | count, get, reset |
| `sig.drift{bufpow=4, alpha=0.01, auto_reset=false}` | p-value of the t-test (0.5 until count > 2*2^bufpow) | count, mean, std, p, drifted (1/0), `restart()` (mean = last sample, count 1) |
| `sig.cusum{target=nil, k=0, h=5, warmup=20}` | +1 rise alarm, -1 fall alarm, 0; target nil = mean of the first `warmup` samples (0 during warmup) | pos, neg, target |
| `sig.cov()` | `push(v)`, v an array (or matrix, flattened row-major) of d values; returns the mean vector | count, mean (array), cov (d x d, sample), corr (d x d) |

## Filters

`push` returns the filtered sample.

| Constructor | Notes |
|---|---|
| `sig.lowpass{fc=Hz}` or `{tau=s}`, `fs=1` | first order, exact for irregular t; first sample initialises (no transient) |
| `sig.highpass{...}` | x - lowpass(x); 0 at the first sample |
| `sig.butter{type="lp"/"hp"/"bp"/"bs", order=2, fc=Hz or {f1,f2}, fs=}` | Butterworth, biquad cascade; first sample sets steady state. Methods: `sos()` returns `{{b0,b1,b2,1,a1,a2},...}`; `response(f)` returns magnitude, phase (rad) |
| `sig.notch{f0=, q=30, fs=}` | RBJ notch; same object type as butter |
| `sig.sos{{b0,b1,b2,a0,a1,a2}, ...}` | custom sections, normalised by a0 |
| `sig.fir{taps={...}}` or `{type="lp", n=, fc=, fs=, window="hamming"}` | taps[1] multiplies the newest sample; first sample fills history. Method `taps()` |
| `sig.fir_design{type=, n=, fc=, fs=, window="hamming"}` | returns the taps array (hp/bs need odd n); unit gain in the pass band |
| `sig.median{n=}` | running median |
| `sig.hampel{n=, k=3}` | outlier replacement by window median; getter `outliers` (replaced samples) |
| `sig.savgol{n=, order=2, deriv=0, fs=1, at="center"/"end"}` | Savitzky-Golay (a fir object; `taps()`); center = delay (n-1)/2 samples |
| `sig.deriv{fs=1}` | (x - x_prev)/dt, 0 at the first sample |
| `sig.integ{fs=1}` | trapezoidal integral from 0 |

## Spectral

| Function / constructor | Returns |
|---|---|
| `sig.fft(re [, im])` | re, im (two arrays), unscaled DFT, any length |
| `sig.ifft(re, im)` | re, im, scaled by 1/n |
| `sig.amp(v [, fs=1 [, window="rect" [, beta=8.6]]])` | `{f={...}, amp={...}}`, n//2+1 bins; a sine of amplitude A reads A at its bin |
| `sig.window(kind, n [, symmetric=false [, beta=8.6]])` | array; kinds `"rect"`, `"hann"`, `"hamming"`, `"blackman"`, `"flattop"`, `"kaiser"` (shape `beta`; `fir`, `fir_design`, `stft`, `welch` take a `beta=` option) |
| `sig.stft{n=, hop=n, window="hann", fs=1, db=false}` | push returns nil, or when a frame completes `{f, amp}` (amp: array for number input, else array of arrays, one per channel, row-major). `get()` returns the last table or nil. `db`: 20*log10 |
| `sig.welch{n=, overlap=n//2, window="hann", fs=1, alpha=nil, db=false}` | push returns nil or `{f, psd}` (one-sided PSD, units^2/Hz, averaged over segments; cumulative, or exponential with alpha). `get()`. `db`: 10*log10 |
| `sig.goertzel{f=, n=, fs=}` | push returns the amplitude of the last completed block of n samples (NaN before the first); getters amp, phase (cosine phase at block start) |
| `sig.peakfreq(f, amp)` | freq, amplitude of the dominant bin (DC excluded), parabolic interpolation |
| `sig.acf(v [, maxlag=n//2 [, fs=1]])` | `{lag={...}, r={...}}`: biased autocorrelation (mean removed, r_0 = 1) for lags 0..maxlag (clamped to n-1); lag in seconds k/fs; FFT, O(n log n); nil if n < 2 or constant. Same as dash.acf but with fs instead of t |
| `sig.pacf(v [, maxlag=n//2 [, fs=1]])` | `{lag, r}`: partial autocorrelation (Durbin-Levinson on the biased acf, as R); NaN after a perfectly predictable step; nil like acf |
| `sig.autocorr{n=, maxlag=n//2, hop=n, fs=1}` | push returns nil or, every hop samples over the last n, `{lag, acf, pacf, ci}` (arrays for number input, else array of arrays per channel; ci = 1.96/sqrt(n), the 95% white-noise band; constant window gives NaN). `get()` |

## Events and time

| Constructor / function | Returns |
|---|---|
| `sig.peaks{delta=, fs=1}` | push: +1 peak confirmed, -1 valley confirmed, 0; getters peak, peak_t, valley, valley_t |
| `sig.schmitt{lo=, hi=, fs=1}` | push: state 1/0 (1 after x > hi, 0 after x < lo; first sample: x > (lo+hi)/2); getters state, edge (+1/-1/0 on the last push), count (edges), t (interpolated time of the last edge), freq (1/interval of the last two rising edges) |
| `sig.zerocross{level=0, hyst=0, fs=1}` | schmitt with lo = level-hyst, hi = level+hyst |
| `sig.time(t)` | number (t, or parsed ISO string) or nil if not a date-time |
| `sig.rate{alpha=0.05}` | `r:push(t)` returns the estimated fs (NaN at first); getters fs, dt, jitter (std of dt), count (periods measured: pushes - 1) |
| `sig.resample{fs=, method="linear"/"hold", maxgap=1000}` | `r:push(x, t)` (t required) returns nil, or `{t={...}, x={...}}` for the grid times k/fs in (t_prev, t]; each x entry shaped as the input |
| `sig.norm(v)`, `sig.dot(a, b)`, `sig.cross(a, b)` | number, number, 3-array |

## Three-phase

Phase order everywhere: a, b, c (arrays index 1, 2, 3). Chunk input (`pll`, `grid` push): one sample as an array `{va, vb, vc}` (with currents `{va, vb, vc, ia, ib, ic}`), or a chunk as a matrix: default `layout="phases"` is 3 (or 6) rows, one per phase, N columns; `layout="samples"` is N rows of 3 (or 6). All phases must come in one field (one push).

| Function / constructor | Returns |
|---|---|
| `sig.clarke(abc [, mode="amplitude"/"power"])` | `{alpha, beta, zero}`; amplitude-invariant (balanced amplitude A gives a vector of length A) or power-invariant (orthonormal) |
| `sig.iclarke(ab0 [, mode])` | `{a, b, c}`, exact inverse |
| `sig.park(abc, theta [, mode])` | `{d, q, zero}`; for va = A cos(theta), balanced abc: d = A, q = 0 |
| `sig.ipark(dq0, theta [, mode])` | `{a, b, c}` |
| `sig.pq(v, i)` | p, q (two numbers), instantaneous (Akagi); balanced sinusoids: 3 Vrms Irms sin(phi) for q |
| `sig.pll{fs=, f0=50, bw=20, layout="phases"}` | DSOGI-PLL; push(sample or chunk) returns the frequency (Hz); getters theta, freq (averaged over one nominal cycle), amp, amp_neg (nil before the first push); `reset()` |
| `sig.grid{fs=, f0=50, vnom=nil, currents=false, harmonics=40, hwin=round(0.2 f0), bw=20, layout="phases", sag=0.9, swell=1.1, interruption=0.1, hyst=0.02}` | power-quality analyser (DSOGI-PLL, synchronous resampling at 128 points per cycle, FFT per cycle). `push(x [, t])` returns true when a cycle completed; `get()` per-cycle table (f, rocof, locked, rotation, v_rms, v_ll, urms_half, v_mag, v_ang, v_seq, v_unb, v_unb0, v_thd; with currents also i_*, p, q, s, pf, dpf, p_tot, q_tot, s_tot, pf_tot); `harmonics()` RMS per order over hwin cycles; `events()` sag/swell/interruption (IEC 61000-4-30, needs vnom), cleared by the call; `inst()` instantaneous p and q of the last push; `reset()` |

### Linear algebra and state estimation

Matrices are tables of rows, arrays are column vectors, numbers are 1 x 1; singular input returns nil, shape errors raise. All but `lms` and `polyval` need `SIGLUA_WITH_EIGEN` (test `if sig.kalman then`).

| Function | Returns |
|---|---|
| `sig.mul(A, B)`, `sig.transpose(A)` | product (array B gives an array), transpose (an array n gives 1 x n) |
| `sig.solve(A, b)` | x with A x = b (A square, full-pivot LU), nil if singular |
| `sig.inv(A)`, `sig.det(A)` | inverse (nil if singular), determinant |
| `sig.lstsq(A, b)` | least-squares, minimum-norm if rank deficient; any shape |
| `sig.chol(A)` | lower L with A = L L', nil if not positive definite |
| `sig.svd(A)` | `{u, s, v}` thin SVD, s descending |
| `sig.eig(A)` | `{values, vectors}` (symmetric: ascending, columns orthonormal); general: real parts plus `values_im`, `vectors_im` if complex |
| `sig.polyfit(x, y, deg)`, `sig.polyval(c, x)` | ascending coefficients (deg 0..20); Horner evaluation (always available) |
| `sig.kalman{F=, H=, Q=, R=, x0=0, P0=I, B=}` | linear Kalman filter. `push(z [, u])` (nil z: predict only) returns the state; `predict([u])`, `update(z)`, `state()`, `cov()`, `innovation()`, `nis()`, `set{F=, H=, Q=, R=, B=}`, `reset()` |
| `sig.rls{n=, lambda=0.99, delta=100}` | recursive least squares. `push(x, d)` (x a number: delay line; an array of n: regressors) returns yhat, e; `weights()`, `error()`, `reset()` |
| `sig.lms{n=, mu=0.5, normalized=true}` | (normalised) LMS, same interface as rls |

## Realtime notes

- Memory is allocated only at construction and when the input shape changes.
- Cost per sample is O(1), except: median, hampel, quantile, mstats and `stats{n, p}`
  (order statistics, O(n) memmove), FIR (O(taps)), and STFT/Welch (O(n log n)
  per completed frame). Windowed stats also recompute their sums from the
  window once every n samples (one O(n) push in n).
- Return tables (`stft`, `welch`, `amp`, `resample`) are created per call.

## C++ usage

```cpp
#include <siglua/filters.hpp>
#include <siglua/stats.hpp>

siglua::Sos lp(siglua::butter(4, siglua::Band::lowpass, 2.0, 100.0));
siglua::Drift drift;               // bufpow 4, alpha 0.01
for (double x : samples) {
  double y = lp.push(x);           // low-passed sample
  drift.push(x);
  if (drift.drifted()) { /* ... */ }
}
```

Each class handles one channel; constructors throw `std::invalid_argument` on
bad parameters. See the headers for the full list.

## Author

Paolo Bosetti, University of Trento.

## Credits

The running statistics and the drift t-test follow
[recurstats](https://github.com/pbosetti/recurstats).

## License

Released under the [Apache License 2.0](LICENSE).
