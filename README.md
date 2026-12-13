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
| `SIGLUA_BUILD_MODULE` | ON at top level, never on Windows | Build `siglua.so` for `require "siglua"` in a stock Lua 5.4 |
| `SIGLUA_LUA_TARGET` | empty | An existing Lua 5.4 library target to bind to (e.g. the dashboard's `dash_lua`). Empty: fetch Lua 5.4.7 |

| Target | What |
|--------|------|
| `siglua` | C++ core, static |
| `siglua_lua` | Lua bindings, static; exports `extern "C" int luaopen_siglua(lua_State*)`, declared in `include/siglua/siglua.h` |
| `siglua_module` | the `siglua.so` Lua module |
| `siglua_run` | test host: `siglua_run file.lua` (global `sig`, standard libs open) |
| `siglua_tests` | unit tests |

## Using it in the MADS dashboard

`integration/mads_dashboard.patch` applies all of this to mads_dashboard (`git apply`), with a unit test for `sig` in `tests/test_script_host.cpp`. It was checked against dashboard commit b78f600, building with `-DFETCHCONTENT_SOURCE_DIR_MADS_DASH_SIGLUA=<path to siglua>`.

In `cmake/Dependencies.cmake`:

```cmake
FetchContent_Declare(siglua GIT_REPOSITORY <siglua repository URL> GIT_TAG main)
set(SIGLUA_LUA_TARGET dash_lua)
FetchContent_MakeAvailable(siglua)
```

Link `siglua_lua` to `mads_dash_ui`. In `src/script/script_host.cpp`, add
`#include <siglua/siglua.h>` and, in `open_libs`:

```cpp
luaL_requiref(L, "sig", luaopen_siglua, 1);
lua_pop(L, 1);
```

Scripts then use the global `sig`. Ready-made scripts are in `examples/`
(each says which field to run it on and which view to use):

| Script | Does |
|--------|------|
| `butter_drift.lua` | 4th-order Butterworth low-pass plus drift detector |
| `waterfall.lua` | STFT spectrogram rows for a Heatmap |
| `vibration.lua` | norm, moving RMS, peak frequency, CUSUM alarm |
| `events.lua` | zero-crossing frequency, peaks, Schmitt state |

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
| `sig.ewma{alpha=0.1}` or `{tau=s, fs=1}` | EW mean | mean, var, std |
| `sig.mstats{n=}` (alias `sig.movavg`) | mean of last n (fewer until full) | count, mean, var, std, rms, min, max, median |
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
| `sig.amp(v [, fs=1 [, window="rect"]])` | `{f={...}, amp={...}}`, n//2+1 bins; a sine of amplitude A reads A at its bin |
| `sig.window(kind, n [, symmetric=false])` | array; kinds `"rect"`, `"hann"`, `"hamming"`, `"blackman"`, `"flattop"` |
| `sig.stft{n=, hop=n, window="hann", fs=1, db=false}` | push returns nil, or when a frame completes `{f, amp}` (amp: array for number input, else array of arrays, one per channel, row-major). `get()` returns the last table or nil. `db`: 20*log10 |
| `sig.welch{n=, overlap=n//2, window="hann", fs=1, alpha=nil, db=false}` | push returns nil or `{f, psd}` (one-sided PSD, units^2/Hz, averaged over segments; cumulative, or exponential with alpha). `get()`. `db`: 10*log10 |
| `sig.goertzel{f=, n=, fs=}` | push returns the amplitude of the last completed block of n samples (NaN before the first); getters amp, phase (cosine phase at block start) |
| `sig.peakfreq(f, amp)` | freq, amplitude of the dominant bin (DC excluded), parabolic interpolation |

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

## Realtime notes

- Memory is allocated only at construction and when the input shape changes.
- Cost per sample is O(1), except: median, hampel and the median of mstats
  (order statistics, O(n) memmove), FIR (O(taps)), and STFT/Welch (O(n log n)
  per completed frame).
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

## Credits

The running statistics and the drift t-test follow
[recurstats](https://github.com/pbosetti/recurstats).
