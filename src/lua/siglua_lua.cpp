// Lua 5.4 bindings of the siglua core: luaopen_siglua() returns the `sig` table.
//
// Error safety: when Lua is compiled as C (as in the MADS dashboard) its
// errors longjmp over C++ frames, skipping destructors. So arguments are read
// into plain values or into buffers owned by the userdata before any C++
// object is built, and core exceptions (std::invalid_argument) are caught by
// guard(), copied out and raised after the C++ locals are gone.

extern "C" {
#include <lauxlib.h>
#include <lua.h>
}

#include "siglua/siglua.h"

#include "siglua/events.hpp"
#include "siglua/filters.hpp"
#include "siglua/spectral.hpp"
#include "siglua/stats.hpp"
#include "siglua/threephase.hpp"
#include "siglua/time.hpp"
#ifdef SIGLUA_HAS_EIGEN
#include "siglua/linalg.hpp"
#endif

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstring>
#include <exception>
#include <new>
#include <numbers>
#include <tuple>
#include <utility>
#include <vector>

namespace {
using namespace siglua;

// Raises f()'s exception message as a Lua error, after f's locals are gone:
// on argument `arg` (constructors and functions: 1 holds what was invalid),
// or a plain error when arg is 0 (methods: a data condition).
template <class F> int guard(lua_State *L, F &&f, int arg = 1) {
  char err[256] = "";
  int nret = 0;
  try {
    nret = f();
  } catch (const std::exception &e) {
    std::snprintf(err, sizeof err, "%s", e.what());
  }
  if (*err)
    return arg ? luaL_argerror(L, arg, err) : luaL_error(L, "%s", err);
  return nret;
}

// Input values and shapes ----------------------------------------------------
struct Shape {
  enum Kind : unsigned char { none, scalar, array, matrix } kind = none;
  std::size_t rows = 0, cols = 0;
  std::size_t n() const { return kind == scalar ? 1 : rows * cols; }
  bool operator==(const Shape &) const = default;
};

double elem(lua_State *L, int tbl, lua_Integer i, int arg) {
  lua_rawgeti(L, tbl, i);
  int isnum;
  const double v = lua_tonumberx(L, -1, &isnum);
  lua_pop(L, 1);
  if (!isnum)
    luaL_argerror(L, arg, "numbers expected");
  if (v != v)
    luaL_argerror(L, arg, "NaN value");
  return v;
}

// x: a number, an array of numbers or a matrix (array of equal rows), flattened
// row-major into `in` (owned by the userdata, so an error here leaks nothing).
Shape read_input(lua_State *L, int arg, std::vector<double> &in) {
  arg = lua_absindex(L, arg);
  if (lua_type(L, arg) == LUA_TNUMBER) {
    const double v = lua_tonumber(L, arg);
    if (v != v)
      luaL_argerror(L, arg, "NaN value");
    in.resize(1);
    in[0] = v;
    return {Shape::scalar, 1, 1};
  }
  if (!lua_istable(L, arg))
    luaL_typeerror(L, arg, "number, array or matrix");
  const std::size_t r = lua_rawlen(L, arg);
  if (r == 0)
    luaL_argerror(L, arg, "empty table");
  if (lua_rawgeti(L, arg, 1) == LUA_TTABLE) {
    const std::size_t c = lua_rawlen(L, -1);
    lua_pop(L, 1);
    if (c == 0)
      luaL_argerror(L, arg, "empty matrix row");
    in.resize(r * c);
    for (std::size_t i = 0; i < r; ++i) {
      if (lua_rawgeti(L, arg, lua_Integer(i + 1)) != LUA_TTABLE ||
          lua_rawlen(L, -1) != c)
        luaL_argerror(L, arg, "matrix rows must be arrays of equal length");
      const int row = lua_gettop(L);
      for (std::size_t j = 0; j < c; ++j)
        in[i * c + j] = elem(L, row, lua_Integer(j + 1), arg);
      lua_pop(L, 1);
    }
    return {Shape::matrix, r, c};
  }
  lua_pop(L, 1);
  in.resize(r);
  for (std::size_t i = 0; i < r; ++i)
    in[i] = elem(L, arg, lua_Integer(i + 1), arg);
  return {Shape::array, 1, r};
}

void push_array(lua_State *L, const double *v, std::size_t n) {
  lua_createtable(L, int(n), 0);
  for (std::size_t i = 0; i < n; ++i) {
    lua_pushnumber(L, v[i]);
    lua_rawseti(L, -2, lua_Integer(i + 1));
  }
}

void push_shaped(lua_State *L, const Shape &s, const double *v) {
  if (s.kind == Shape::scalar) {
    lua_pushnumber(L, v[0]);
  } else if (s.kind == Shape::array) {
    push_array(L, v, s.cols);
  } else {
    lua_createtable(L, int(s.rows), 0);
    for (std::size_t i = 0; i < s.rows; ++i) {
      push_array(L, v + i * s.cols, s.cols);
      lua_rawseti(L, -2, lua_Integer(i + 1));
    }
  }
}

// A table of numbers at `arg`: checks it, returns its length.
std::size_t check_numbers(lua_State *L, int arg) {
  luaL_checktype(L, arg, LUA_TTABLE);
  const std::size_t n = lua_rawlen(L, arg);
  for (std::size_t i = 0; i < n; ++i)
    elem(L, arg, lua_Integer(i + 1), arg);
  return n;
}

// Reads element i (0-based) of a table already checked by check_numbers.
double num_at(lua_State *L, int arg, std::size_t i) {
  lua_rawgeti(L, arg, lua_Integer(i + 1));
  const double v = lua_tonumber(L, -1);
  lua_pop(L, 1);
  return v;
}

// t: absent/nil (NaN: the object's sample clock), seconds, or ISO 8601 string.
double opt_time(lua_State *L, int arg) {
  switch (lua_type(L, arg)) {
  case LUA_TNONE:
  case LUA_TNIL: return NAN;
  case LUA_TNUMBER: return lua_tonumber(L, arg);
  case LUA_TSTRING:
    if (const auto t = parse_iso8601(lua_tostring(L, arg)))
      return *t;
    return luaL_argerror(L, arg, "not an ISO 8601 date-time"), NAN;
  default:
    return luaL_typeerror(L, arg, "number or ISO 8601 string"), NAN;
  }
}

double req_time(lua_State *L, int arg) {
  const double t = opt_time(L, arg);
  if (std::isnan(t))
    luaL_argerror(L, arg, "time required");
  return t;
}

// Options: the table at argument 1 (absent or nil = defaults) -----------------
int opt_error(lua_State *L, const char *key, const char *what) {
  return luaL_argerror(L, 1, lua_pushfstring(L, "option '%s' %s", key, what));
}

void check_opts(lua_State *L) {
  if (!lua_isnoneornil(L, 1))
    luaL_checktype(L, 1, LUA_TTABLE);
}

bool has_opt(lua_State *L, const char *key) {
  check_opts(L);
  if (!lua_istable(L, 1))
    return false;
  const bool has = lua_getfield(L, 1, key) != LUA_TNIL;
  lua_pop(L, 1);
  return has;
}

double opt_num(lua_State *L, const char *key, double def) {
  if (!has_opt(L, key))
    return def;
  lua_getfield(L, 1, key);
  int isnum;
  const double v = lua_tonumberx(L, -1, &isnum);
  lua_pop(L, 1);
  if (!isnum || v != v)
    opt_error(L, key, "must be a number");
  return v;
}

double req_num(lua_State *L, const char *key) {
  if (!has_opt(L, key))
    opt_error(L, key, "is required");
  return opt_num(L, key, 0);
}

std::size_t opt_count(lua_State *L, const char *key, double def) {
  const double v = std::isnan(def) ? req_num(L, key) : opt_num(L, key, def);
  if (!(v >= 1 && v <= 1e8 && v == std::floor(v)))
    opt_error(L, key, "must be a positive integer");
  return std::size_t(v);
}

bool opt_bool(lua_State *L, const char *key, bool def) {
  if (!has_opt(L, key))
    return def;
  lua_getfield(L, 1, key);
  const bool v = lua_toboolean(L, -1);
  lua_pop(L, 1);
  return v;
}

// Index of the option's string in `names` (nullptr-terminated), or `def`.
int opt_enum(lua_State *L, const char *key, int def, const char *const names[]) {
  if (!has_opt(L, key))
    return def;
  lua_getfield(L, 1, key);
  const char *s = lua_tostring(L, -1);
  lua_pop(L, 1); // the string stays referenced by the options table
  for (int i = 0; s && names[i]; ++i)
    if (std::strcmp(s, names[i]) == 0)
      return i;
  return opt_error(L, key, "has an unknown value");
}

double opt_period(lua_State *L) {
  const double fs = opt_num(L, "fs", 1);
  if (!(fs > 0))
    opt_error(L, "fs", "must be positive");
  return 1 / fs;
}

const char *const kWindows[] = {"rect",    "hann",   "hamming", "blackman",
                                "flattop", "kaiser", nullptr};
constexpr double kKaiserBeta = 8.6;
const char *const kBands[] = {"lp",      "hp",       "bp",       "bs",
                              "lowpass", "highpass", "bandpass", "bandstop",
                              nullptr};

Window opt_window(lua_State *L, Window def) {
  return Window(opt_enum(L, "window", int(def), kWindows));
}

// fc: a number (lp, hp) or {f1, f2} (bp, bs). Returns the band.
Band opt_band(lua_State *L, double &f1, double &f2) {
  const Band band = Band(opt_enum(L, "type", 0, kBands) % 4);
  const bool two = band == Band::bandpass || band == Band::bandstop;
  if (!has_opt(L, "fc"))
    opt_error(L, "fc", "is required");
  lua_getfield(L, 1, "fc");
  if (two) {
    if (!lua_istable(L, -1) || lua_rawlen(L, -1) != 2)
      opt_error(L, "fc", "must be {f1, f2} for band filters");
    const int t = lua_gettop(L);
    f1 = elem(L, t, 1, 1);
    f2 = elem(L, t, 2, 1);
  } else {
    if (!lua_isnumber(L, -1))
      opt_error(L, "fc", "must be a number for lp and hp");
    f1 = lua_tonumber(L, -1);
    f2 = 0;
  }
  lua_pop(L, 1);
  return band;
}

// Userdata types -------------------------------------------------------------
template <class U> constexpr const char *kName = nullptr;

template <class U> U *self(lua_State *L) {
  return static_cast<U *>(luaL_checkudata(L, 1, kName<U>));
}

template <class U, class... A> U *new_ud(lua_State *L, A &&...a) {
  void *mem = lua_newuserdatauv(L, sizeof(U), 0);
  U *u = new (mem) U(std::forward<A>(a)...); // may throw: no metatable yet
  luaL_setmetatable(L, kName<U>);
  return u;
}

template <class U> int m_gc(lua_State *L) {
  self<U>(L)->~U();
  return 0;
}

/// Element-wise object: one copy of `proto` per channel of the input.
template <class T> struct Obj {
  using chan = T;
  explicit Obj(T p) : proto(std::move(p)) {}
  T proto;
  Shape shape;
  std::vector<T> ch;
  std::vector<double> in, out;
  void adapt(const Shape &s) { // a new shape restarts
    if (s == shape)
      return;
    shape = s;
    ch.assign(s.n(), proto);
    out.resize(s.n());
  }
};

struct IirObj : Obj<Sos> {
  using Obj::Obj;
  double fs = NAN;
};
struct SpecObj : Obj<Spectrum> {
  using Obj::Obj;
  bool psd = false, db = false;
};
struct Fractions {
  std::vector<double> p; // fractions in [0, 1]
  bool many = false;     // p given as an array: results are arrays
};
struct QuantObj : Obj<SortedWindow>, Fractions {
  using Obj::Obj;
};
struct MStatsObj : Obj<MStats>, Fractions { // p empty: not sorted
  using Obj::Obj;
};
struct AcObj : Obj<Autocorr> {
  using Obj::Obj;
  double fs = 1, ci = NAN;
};
struct CovObj {
  Cov c;
  std::vector<double> in, out;
};
struct RateObj {
  Rate r;
};
struct ResObj {
  explicit ResObj(Resampler r) : rs(std::move(r)) {}
  Resampler rs;
  Shape shape;
  std::vector<double> in, ts, xs;
};

#define SIGLUA_NAME(U, s) template <> constexpr const char *kName<U> = s;
SIGLUA_NAME(Obj<Stats>, "sig.stats")
SIGLUA_NAME(Obj<Ewma>, "sig.ewma")
SIGLUA_NAME(MStatsObj, "sig.mstats")
SIGLUA_NAME(Obj<Drift>, "sig.drift")
SIGLUA_NAME(Obj<Cusum>, "sig.cusum")
SIGLUA_NAME(Obj<Lowpass1>, "sig.lowpass")
SIGLUA_NAME(IirObj, "sig.iir")
SIGLUA_NAME(Obj<Fir>, "sig.fir")
SIGLUA_NAME(Obj<Median>, "sig.median")
SIGLUA_NAME(Obj<Hampel>, "sig.hampel")
SIGLUA_NAME(Obj<Deriv>, "sig.deriv")
SIGLUA_NAME(Obj<Integ>, "sig.integ")
SIGLUA_NAME(SpecObj, "sig.spectrum")
SIGLUA_NAME(Obj<Goertzel>, "sig.goertzel")
SIGLUA_NAME(AcObj, "sig.autocorr")
SIGLUA_NAME(QuantObj, "sig.quantile")
SIGLUA_NAME(Obj<Peaks>, "sig.peaks")
SIGLUA_NAME(Obj<Schmitt>, "sig.schmitt")
SIGLUA_NAME(CovObj, "sig.cov")
SIGLUA_NAME(RateObj, "sig.rate")
SIGLUA_NAME(ResObj, "sig.resample")
#undef SIGLUA_NAME

// Element-wise methods -------------------------------------------------------
template <class U> int m_push(lua_State *L) {
  U *o = self<U>(L);
  const double t = opt_time(L, 3);
  const Shape s = read_input(L, 2, o->in);
  o->adapt(s);
  for (std::size_t i = 0; i < o->ch.size(); ++i)
    o->out[i] = o->ch[i].push(o->in[i], t);
  push_shaped(L, s, o->out.data());
  return 1;
}

template <class U> int m_reset(lua_State *L) {
  U *o = self<U>(L);
  o->shape = {};
  o->ch.clear();
  return 0;
}

template <class U, double (U::chan::*F)() const> int m_get(lua_State *L) {
  U *o = self<U>(L);
  if (o->ch.empty())
    return lua_pushnil(L), 1;
  for (std::size_t i = 0; i < o->ch.size(); ++i)
    o->out[i] = (o->ch[i].*F)();
  push_shaped(L, o->shape, o->out.data());
  return 1;
}

// Metatable with push, reset, __gc and the extra methods (which may override).
template <class U> void def_obj(lua_State *L, const luaL_Reg *extra) {
  luaL_newmetatable(L, kName<U>);
  lua_pushcfunction(L, m_gc<U>);
  lua_setfield(L, -2, "__gc");
  lua_newtable(L);
  if constexpr (requires { typename U::chan; }) {
    lua_pushcfunction(L, m_reset<U>);
    lua_setfield(L, -2, "reset");
  }
  // Not `requires(typename U::chan c)`: an invalid parameter type is a hard
  // error before CWG2565 (clang < 16), not `false`.
  if constexpr (requires { std::declval<typename U::chan &>().push(0.0, 0.0); }) {
    lua_pushcfunction(L, m_push<U>);
    lua_setfield(L, -2, "push");
  }
  if (extra)
    luaL_setfuncs(L, extra, 0);
  lua_setfield(L, -2, "__index");
  lua_pop(L, 1);
}

#define GET(U, name, fn) {name, m_get<U, &U::chan::fn>}

// Constructors: statistics ---------------------------------------------------
// Reads option p (a fraction or an array of them, in [0, 1]) into f. Call with
// the object holding f on the stack, so that an error cannot leak f.
void read_fractions(lua_State *L, Fractions &f, bool allow_empty) {
  lua_getfield(L, 1, "p");
  f.many = lua_istable(L, -1);
  if (!f.many && !lua_isnumber(L, -1))
    opt_error(L, "p", "must be a number or an array of numbers");
  const std::size_t np = f.many ? lua_rawlen(L, -1) : 1;
  if (np == 0 && !allow_empty)
    opt_error(L, "p", "must not be empty");
  f.p.resize(np);
  for (std::size_t k = 0; k < np; ++k) {
    double v = NAN;
    if (f.many) {
      lua_rawgeti(L, -1, lua_Integer(k + 1));
      v = lua_isnumber(L, -1) ? lua_tonumber(L, -1) : NAN;
      lua_pop(L, 1);
    } else {
      v = lua_tonumber(L, -1);
    }
    if (!(v >= 0 && v <= 1))
      opt_error(L, "p", "fractions must be numbers in [0, 1]");
    f.p[k] = v;
  }
  lua_pop(L, 1);
}

// Window of n samples; sorted (median, quantile) when p is non-empty, or by
// default for sig.mstats (p = 0.5).
int windowed_stats(lua_State *L, bool sorted) {
  const std::size_t n = opt_count(L, "n", NAN);
  const bool has_p = has_opt(L, "p");
  if (has_p) {
    lua_getfield(L, 1, "p");
    sorted = !lua_istable(L, -1) || lua_rawlen(L, -1) > 0;
    lua_pop(L, 1);
  }
  MStatsObj *o = nullptr;
  guard(L, [&] { return o = new_ud<MStatsObj>(L, MStats(n, sorted)), 1; });
  if (has_p)
    read_fractions(L, *o, true);
  else if (sorted)
    o->p.assign(1, 0.5);
  return 1;
}

int l_stats(lua_State *L) {
  if (has_opt(L, "n"))
    return windowed_stats(L, false);
  if (has_opt(L, "p"))
    opt_error(L, "p", "needs n (no quantiles over all samples)");
  return guard(L, [&] { return new_ud<Obj<Stats>>(L, Stats{}), 1; });
}

int l_ewma(lua_State *L) {
  const bool tau_mode = has_opt(L, "tau");
  const double alpha = opt_num(L, "alpha", 0.1),
               tau = tau_mode ? req_num(L, "tau") : NAN, period = opt_period(L);
  return guard(L, [&] {
    return new_ud<Obj<Ewma>>(L, Ewma(alpha, tau, period)), 1;
  });
}

int l_mstats(lua_State *L) { return windowed_stats(L, true); }

// a distinct function, so that error messages name sig.mstats, not the alias
int l_movavg(lua_State *L) { return l_mstats(L); }

// Quantiles over the last n samples (all samples while fewer), linear
// interpolation between order statistics. p: a fraction or an array of them.
int l_quantile(lua_State *L) {
  const std::size_t n = opt_count(L, "n", NAN);
  if (!has_opt(L, "p"))
    opt_error(L, "p", "is required");
  QuantObj *o = nullptr;
  guard(L, [&] { return o = new_ud<QuantObj>(L, SortedWindow(n)), 1; });
  read_fractions(L, *o, false);
  return 1;
}

// One table shaped as the input per fraction; a bare shaped value for a
// single p (number p); for number input with an array p, an array.
template <class U> int quant_result(lua_State *L, U *o) {
  if (o->ch.empty())
    return lua_pushnil(L), 1;
  const std::size_t np = o->p.size();
  auto fill = [&](std::size_t k) {
    for (std::size_t i = 0; i < o->ch.size(); ++i)
      o->out[i] = o->ch[i].quantile(o->p[k]);
  };
  if (!o->many) {
    fill(0);
    push_shaped(L, o->shape, o->out.data());
    return 1;
  }
  lua_createtable(L, int(np), 0);
  for (std::size_t k = 0; k < np; ++k) {
    fill(k);
    push_shaped(L, o->shape, o->out.data());
    lua_rawseti(L, -2, lua_Integer(k + 1));
  }
  return 1;
}

int m_quant_push(lua_State *L) {
  QuantObj *o = self<QuantObj>(L);
  const Shape s = read_input(L, 2, o->in);
  o->adapt(s);
  for (std::size_t i = 0; i < o->ch.size(); ++i)
    o->ch[i].push(o->in[i]);
  return quant_result(L, o);
}

int m_quant_get(lua_State *L) { return quant_result(L, self<QuantObj>(L)); }

// median and quantile of windowed stats need the sorted window (option p).
MStatsObj *sorted_stats(lua_State *L) {
  MStatsObj *o = self<MStatsObj>(L);
  if (!o->proto.sorted())
    luaL_error(L, "median and quantile need option p (non-empty)");
  return o;
}
int m_ms_median(lua_State *L) {
  sorted_stats(L);
  return m_get<MStatsObj, &MStats::median>(L);
}
int m_ms_quantile(lua_State *L) { return quant_result(L, sorted_stats(L)); }

int m_quant_count(lua_State *L) {
  QuantObj *o = self<QuantObj>(L);
  if (o->ch.empty())
    return lua_pushnil(L), 1;
  return lua_pushinteger(L, lua_Integer(o->ch[0].size())), 1;
}

int l_drift(lua_State *L) {
  const double bufpow = opt_num(L, "bufpow", 4), alpha = opt_num(L, "alpha", 0.01);
  const bool ar = opt_bool(L, "auto_reset", false);
  if (!(bufpow >= 1 && bufpow <= 16 && bufpow == std::floor(bufpow)))
    opt_error(L, "bufpow", "must be an integer in 1..16");
  return guard(L, [&] {
    return new_ud<Obj<Drift>>(L, Drift(unsigned(bufpow), alpha, ar)), 1;
  });
}

int m_drift_restart(lua_State *L) {
  for (Drift &d : self<Obj<Drift>>(L)->ch)
    d.restart();
  return 0;
}

int l_cusum(lua_State *L) {
  const double target = opt_num(L, "target", NAN), k = opt_num(L, "k", 0),
               h = opt_num(L, "h", 5);
  const std::size_t warmup = opt_count(L, "warmup", 20);
  return guard(L, [&] {
    return new_ud<Obj<Cusum>>(L, Cusum(target, k, h, warmup)), 1;
  });
}

int l_cov(lua_State *L) {
  check_opts(L);
  return guard(L, [&] { return new_ud<CovObj>(L), 1; });
}

int m_cov_push(lua_State *L) {
  CovObj *o = self<CovObj>(L);
  const Shape s = read_input(L, 2, o->in);
  o->c.push(o->in.data(), s.n());
  o->out.resize(s.n());
  for (std::size_t i = 0; i < s.n(); ++i)
    o->out[i] = o->c.mean(i);
  push_array(L, o->out.data(), s.n());
  return 1;
}

int m_cov_count(lua_State *L) {
  return lua_pushnumber(L, self<CovObj>(L)->c.count()), 1;
}

int m_cov_mean(lua_State *L) {
  CovObj *o = self<CovObj>(L);
  if (!o->c.dim())
    return lua_pushnil(L), 1;
  return push_array(L, o->out.data(), o->c.dim()), 1;
}

template <bool Corr> int m_cov_matrix(lua_State *L) {
  CovObj *o = self<CovObj>(L);
  const std::size_t d = o->c.dim();
  if (!d)
    return lua_pushnil(L), 1;
  lua_createtable(L, int(d), 0);
  for (std::size_t i = 0; i < d; ++i) {
    lua_createtable(L, int(d), 0);
    for (std::size_t j = 0; j < d; ++j) {
      lua_pushnumber(L, Corr ? o->c.corr(i, j) : o->c.cov(i, j));
      lua_rawseti(L, -2, lua_Integer(j + 1));
    }
    lua_rawseti(L, -2, lua_Integer(i + 1));
  }
  return 1;
}

int m_cov_reset(lua_State *L) {
  self<CovObj>(L)->c.reset();
  return 0;
}

// Constructors: filters ------------------------------------------------------
template <bool High> int l_lowpass(lua_State *L) {
  double fc;
  if (has_opt(L, "tau")) {
    const double tau = req_num(L, "tau");
    if (!(tau > 0))
      opt_error(L, "tau", "must be positive");
    fc = 1 / (2 * std::numbers::pi * tau);
  } else {
    if (!has_opt(L, "fc"))
      opt_error(L, "fc", "(or tau) is required");
    fc = req_num(L, "fc");
  }
  const double period = opt_period(L);
  return guard(L, [&] {
    return new_ud<Obj<Lowpass1>>(L, Lowpass1(fc, period, High)), 1;
  });
}

int l_butter(lua_State *L) {
  double f1, f2;
  const Band band = opt_band(L, f1, f2);
  const double order = opt_num(L, "order", 2), fs = req_num(L, "fs");
  if (order != std::floor(order))
    opt_error(L, "order", "must be an integer");
  return guard(L, [&] {
    new_ud<IirObj>(L, Sos(butter(int(order), band, f1, fs, f2)))->fs = fs;
    return 1;
  });
}

int l_notch(lua_State *L) {
  const double f0 = req_num(L, "f0"), q = opt_num(L, "q", 30),
               fs = req_num(L, "fs");
  return guard(L, [&] {
    new_ud<IirObj>(L, Sos({notch(f0, q, fs)}))->fs = fs;
    return 1;
  });
}

// sig.sos{{b0, b1, b2, a0, a1, a2}, ...}
int l_sos(lua_State *L) {
  luaL_checktype(L, 1, LUA_TTABLE);
  const std::size_t ns = lua_rawlen(L, 1);
  if (ns == 0)
    luaL_argerror(L, 1, "no sections");
  for (std::size_t i = 0; i < ns; ++i) {
    lua_rawgeti(L, 1, lua_Integer(i + 1));
    if (check_numbers(L, -1) != 6 || num_at(L, lua_gettop(L), 3) == 0)
      luaL_argerror(L, 1, "sections are {b0, b1, b2, a0, a1, a2}, a0 ~= 0");
    lua_pop(L, 1);
  }
  return guard(L, [&] {
    std::vector<Biquad> s(ns);
    for (std::size_t i = 0; i < ns; ++i) {
      lua_rawgeti(L, 1, lua_Integer(i + 1));
      const int t = lua_gettop(L);
      double c[6];
      for (std::size_t k = 0; k < 6; ++k)
        c[k] = num_at(L, t, k);
      lua_pop(L, 1);
      s[i] = {c[0] / c[3], c[1] / c[3], c[2] / c[3], c[4] / c[3], c[5] / c[3]};
    }
    new_ud<IirObj>(L, Sos(std::move(s)));
    return 1;
  });
}

int m_iir_sos(lua_State *L) {
  const auto &s = self<IirObj>(L)->proto.sections();
  lua_createtable(L, int(s.size()), 0);
  for (std::size_t i = 0; i < s.size(); ++i) {
    const double c[6] = {s[i].b0, s[i].b1, s[i].b2, 1, s[i].a1, s[i].a2};
    push_array(L, c, 6);
    lua_rawseti(L, -2, lua_Integer(i + 1));
  }
  return 1;
}

// f:response(f [, fs]) -> magnitude, phase (rad)
int m_iir_response(lua_State *L) {
  IirObj *o = self<IirObj>(L);
  const double f = luaL_checknumber(L, 2), fs = luaL_optnumber(L, 3, o->fs);
  luaL_argcheck(L, fs > 0, 3, "fs required (positive)");
  const cplx h = o->proto.response(f, fs);
  lua_pushnumber(L, std::abs(h));
  lua_pushnumber(L, std::arg(h));
  return 2;
}

// Reads the FIR design options; returns the taps (call inside guard()).
struct FirSpec {
  Band band;
  std::size_t n;
  double f1, f2, fs, beta;
  Window w;
};
FirSpec fir_spec(lua_State *L) {
  FirSpec s;
  s.band = opt_band(L, s.f1, s.f2);
  s.n = opt_count(L, "n", NAN);
  s.fs = req_num(L, "fs");
  s.w = opt_window(L, Window::hamming);
  s.beta = opt_num(L, "beta", kKaiserBeta);
  return s;
}

int l_fir(lua_State *L) {
  if (has_opt(L, "taps")) {
    lua_getfield(L, 1, "taps");
    const int t = lua_gettop(L);
    const std::size_t n = check_numbers(L, t);
    if (n == 0)
      opt_error(L, "taps", "must not be empty");
    return guard(L, [&] {
      std::vector<double> h(n);
      for (std::size_t i = 0; i < n; ++i)
        h[i] = num_at(L, t, i);
      new_ud<Obj<Fir>>(L, Fir(std::move(h)));
      return 1;
    });
  }
  const FirSpec s = fir_spec(L);
  return guard(L, [&] {
    new_ud<Obj<Fir>>(L, Fir(fir_design(s.band, s.n, s.f1, s.fs, s.f2, s.w, s.beta)));
    return 1;
  });
}

int l_fir_design(lua_State *L) {
  const FirSpec s = fir_spec(L);
  return guard(L, [&] {
    const auto h = fir_design(s.band, s.n, s.f1, s.fs, s.f2, s.w, s.beta);
    push_array(L, h.data(), h.size());
    return 1;
  });
}

int m_fir_taps(lua_State *L) {
  const auto &h = self<Obj<Fir>>(L)->proto.taps();
  push_array(L, h.data(), h.size());
  return 1;
}

int l_median(lua_State *L) {
  const std::size_t n = opt_count(L, "n", NAN);
  return guard(L, [&] { return new_ud<Obj<Median>>(L, Median(n)), 1; });
}

int l_hampel(lua_State *L) {
  const std::size_t n = opt_count(L, "n", NAN);
  const double k = opt_num(L, "k", 3);
  return guard(L, [&] { return new_ud<Obj<Hampel>>(L, Hampel(n, k)), 1; });
}

int l_savgol(lua_State *L) {
  static const char *const at[] = {"center", "end", nullptr};
  const std::size_t n = opt_count(L, "n", NAN);
  const double order = opt_num(L, "order", 2), deriv = opt_num(L, "deriv", 0);
  const double period = opt_period(L);
  const bool at_end = opt_enum(L, "at", 0, at) == 1;
  if (order != std::floor(order) || deriv != std::floor(deriv))
    opt_error(L, "order", "and deriv must be integers");
  return guard(L, [&] {
    new_ud<Obj<Fir>>(L, Fir(savgol(n, int(order), int(deriv), period, at_end)));
    return 1;
  });
}

template <class T> int l_timed(lua_State *L) { // Deriv, Integ
  const double period = opt_period(L);
  return guard(L, [&] { return new_ud<Obj<T>>(L, T(period)), 1; });
}

// Spectral -------------------------------------------------------------------
template <bool Psd> int l_spectrum(lua_State *L) {
  const std::size_t n = opt_count(L, "n", NAN);
  std::size_t hop = n;
  if (Psd) {
    const double ov = opt_num(L, "overlap", double(n / 2));
    if (!(ov >= 0 && ov < double(n) && ov == std::floor(ov)))
      opt_error(L, "overlap", "must be an integer in 0..n-1");
    hop = n - std::size_t(ov);
  } else {
    hop = opt_count(L, "hop", double(n));
  }
  const Window w = opt_window(L, Window::hann);
  const double beta = opt_num(L, "beta", kKaiserBeta);
  const double fs = 1 / opt_period(L), alpha = Psd ? opt_num(L, "alpha", NAN) : NAN;
  const bool db = opt_bool(L, "db", false);
  return guard(L, [&] {
    SpecObj *o = new_ud<SpecObj>(L, Spectrum(n, hop, w, fs, Psd, alpha, beta));
    o->psd = Psd;
    o->db = db;
    return 1;
  });
}

// {f = {...}, amp|psd = values}: values per channel (an array for a number input).
int spec_result(lua_State *L, SpecObj *o) {
  if (o->ch.empty() || o->ch[0].frames() == 0)
    return lua_pushnil(L), 1;
  const Spectrum &c0 = o->ch[0];
  const std::size_t nb = c0.bins();
  lua_createtable(L, 0, 2);
  lua_createtable(L, int(nb), 0);
  for (std::size_t k = 0; k < nb; ++k) {
    lua_pushnumber(L, c0.freq(k));
    lua_rawseti(L, -2, lua_Integer(k + 1));
  }
  lua_setfield(L, -2, "f");
  const auto push_ch = [&](const Spectrum &c) {
    lua_createtable(L, int(nb), 0);
    for (std::size_t k = 0; k < nb; ++k) {
      const double v = c.value()[k];
      lua_pushnumber(L, !o->db ? v : (o->psd ? 10 : 20) * std::log10(v));
      lua_rawseti(L, -2, lua_Integer(k + 1));
    }
  };
  if (o->shape.kind == Shape::scalar) {
    push_ch(c0);
  } else {
    lua_createtable(L, int(o->ch.size()), 0);
    for (std::size_t i = 0; i < o->ch.size(); ++i) {
      push_ch(o->ch[i]);
      lua_rawseti(L, -2, lua_Integer(i + 1));
    }
  }
  lua_setfield(L, -2, o->psd ? "psd" : "amp");
  return 1;
}

int m_spec_push(lua_State *L) {
  SpecObj *o = self<SpecObj>(L);
  const Shape s = read_input(L, 2, o->in);
  o->adapt(s);
  bool ready = false;
  for (std::size_t i = 0; i < o->ch.size(); ++i) // channels in lockstep
    ready = o->ch[i].push(o->in[i]);
  return ready ? spec_result(L, o) : (lua_pushnil(L), 1);
}

int m_spec_get(lua_State *L) { return spec_result(L, self<SpecObj>(L)); }

// {lag = {k / fs}, <key> = values}: values per channel (an array for a number).
void push_lags(lua_State *L, std::size_t nl, double fs) {
  lua_createtable(L, int(nl), 0);
  for (std::size_t k = 0; k < nl; ++k) {
    lua_pushnumber(L, double(k) / fs);
    lua_rawseti(L, -2, lua_Integer(k + 1));
  }
  lua_setfield(L, -2, "lag");
}

// sig.acf(v [, maxlag [, fs]]) / sig.pacf(...) -> {lag, r}; nil if v has fewer
// than 2 samples or is constant. maxlag: default n // 2, at most n - 1 (as
// the MADS dashboard's dash.acf).
template <bool Partial> int l_acf(lua_State *L) {
  const std::size_t n = check_numbers(L, 1);
  const lua_Integer ml = luaL_optinteger(L, 2, lua_Integer(n / 2));
  const double fs = luaL_optnumber(L, 3, 1);
  luaL_argcheck(L, ml >= 0, 2, "must not be negative");
  luaL_argcheck(L, fs > 0, 3, "must be positive");
  if (n < 2)
    return lua_pushnil(L), 1;
  const std::size_t maxlag = std::min(std::size_t(ml), n - 1);
  return guard(L, [&] {
    std::vector<double> x(n), r(maxlag + 1);
    for (std::size_t i = 0; i < n; ++i)
      x[i] = num_at(L, 1, i);
    if (!Acf(n, maxlag)(x.data(), r.data())) {
      lua_pushnil(L);
      return 1;
    }
    if (Partial) {
      std::vector<double> p(maxlag + 1), work(2 * (maxlag + 1));
      pacf(r.data(), maxlag, p.data(), work.data());
      r.swap(p);
    }
    lua_createtable(L, 0, 2);
    push_lags(L, maxlag + 1, fs);
    push_array(L, r.data(), r.size());
    lua_setfield(L, -2, "r");
    return 1;
  });
}

int l_autocorr(lua_State *L) {
  const std::size_t n = opt_count(L, "n", NAN);
  const double ml = opt_num(L, "maxlag", double(n / 2));
  if (!(ml >= 0 && ml < double(n) && ml == std::floor(ml)))
    opt_error(L, "maxlag", "must be an integer in 0..n-1");
  const std::size_t hop = opt_count(L, "hop", double(n));
  const double fs = 1 / opt_period(L);
  return guard(L, [&] {
    AcObj *o = new_ud<AcObj>(L, Autocorr(n, std::size_t(ml), hop));
    o->fs = fs;
    o->ci = 1.96 / std::sqrt(double(n));
    return 1;
  });
}

// {lag, acf, pacf, ci}: acf and pacf per channel (arrays for a number input).
int ac_result(lua_State *L, AcObj *o) {
  if (o->ch.empty() || o->ch[0].frames() == 0)
    return lua_pushnil(L), 1;
  const std::size_t nl = o->ch[0].acf().size();
  lua_createtable(L, 0, 4);
  push_lags(L, nl, o->fs);
  for (int which = 0; which < 2; ++which) {
    const auto values = [&](const Autocorr &c) -> const std::vector<double> & {
      return which ? c.pacf() : c.acf();
    };
    if (o->shape.kind == Shape::scalar) {
      push_array(L, values(o->ch[0]).data(), nl);
    } else {
      lua_createtable(L, int(o->ch.size()), 0);
      for (std::size_t i = 0; i < o->ch.size(); ++i) {
        push_array(L, values(o->ch[i]).data(), nl);
        lua_rawseti(L, -2, lua_Integer(i + 1));
      }
    }
    lua_setfield(L, -2, which ? "pacf" : "acf");
  }
  lua_pushnumber(L, o->ci);
  lua_setfield(L, -2, "ci");
  return 1;
}

int m_ac_push(lua_State *L) {
  AcObj *o = self<AcObj>(L);
  const Shape s = read_input(L, 2, o->in);
  o->adapt(s);
  bool ready = false;
  for (std::size_t i = 0; i < o->ch.size(); ++i) // channels in lockstep
    ready = o->ch[i].push(o->in[i]);
  return ready ? ac_result(L, o) : (lua_pushnil(L), 1);
}

int m_ac_get(lua_State *L) { return ac_result(L, self<AcObj>(L)); }

int l_goertzel(lua_State *L) {
  const double f = req_num(L, "f"), fs = req_num(L, "fs");
  const std::size_t n = opt_count(L, "n", NAN);
  return guard(L, [&] { return new_ud<Obj<Goertzel>>(L, Goertzel(f, n, fs)), 1; });
}

// sig.fft(re [, im]) / sig.ifft(re, im) -> re, im
template <bool Inverse> int l_fft(lua_State *L) {
  const std::size_t n = check_numbers(L, 1);
  luaL_argcheck(L, n > 0, 1, "empty");
  const bool has_im = Inverse || !lua_isnoneornil(L, 2);
  if (has_im)
    luaL_argcheck(L, check_numbers(L, 2) == n, 2, "re and im lengths differ");
  // shortcut: a Lua out-of-memory error while pushing the results leaks the
  // vectors (longjmp); harmless unless memory is already exhausted.
  return guard(L, [&] {
    std::vector<cplx> a(n);
    for (std::size_t i = 0; i < n; ++i)
      a[i] = {num_at(L, 1, i), has_im ? num_at(L, 2, i) : 0.0};
    Fft plan(n);
    plan(a.data(), Inverse);
    for (int part = 0; part < 2; ++part) {
      lua_createtable(L, int(n), 0);
      for (std::size_t i = 0; i < n; ++i) {
        lua_pushnumber(L, part ? a[i].imag() : a[i].real());
        lua_rawseti(L, -2, lua_Integer(i + 1));
      }
    }
    return 2;
  });
}

// sig.amp(v [, fs [, window [, beta]]]) -> {f, amp}
int l_amp(lua_State *L) {
  const std::size_t n = check_numbers(L, 1);
  const double fs = luaL_optnumber(L, 2, 1);
  const int w = luaL_checkoption(L, 3, "rect", kWindows);
  const double beta = luaL_optnumber(L, 4, kKaiserBeta);
  luaL_argcheck(L, n >= 2, 1, "need at least 2 samples");
  luaL_argcheck(L, fs > 0, 2, "must be positive");
  return guard(L, [&] {
    Spectrum s(n, n, Window(w), fs, false, NAN, beta);
    for (std::size_t i = 0; i < n; ++i)
      s.push(num_at(L, 1, i));
    lua_createtable(L, 0, 2);
    lua_createtable(L, int(s.bins()), 0);
    for (std::size_t k = 0; k < s.bins(); ++k) {
      lua_pushnumber(L, s.freq(k));
      lua_rawseti(L, -2, lua_Integer(k + 1));
    }
    lua_setfield(L, -2, "f");
    push_array(L, s.value().data(), s.bins());
    lua_setfield(L, -2, "amp");
    return 1;
  });
}

// sig.window(kind, n [, symmetric [, beta]])
int l_window(lua_State *L) {
  const int w = luaL_checkoption(L, 1, nullptr, kWindows);
  const lua_Integer n = luaL_checkinteger(L, 2);
  luaL_argcheck(L, n >= 1 && n <= 100000000, 2, "must be a positive integer");
  const bool sym = lua_toboolean(L, 3);
  const double beta = luaL_optnumber(L, 4, kKaiserBeta);
  return guard(L, [&] {
    const auto v = window(Window(w), std::size_t(n), !sym, beta);
    push_array(L, v.data(), v.size());
    return 1;
  });
}

int l_peakfreq(lua_State *L) {
  const std::size_t n = check_numbers(L, 1);
  luaL_argcheck(L, check_numbers(L, 2) == n, 2, "f and amp lengths differ");
  luaL_argcheck(L, n > 0, 1, "empty");
  return guard(L, [&] {
    std::vector<double> f(n), a(n);
    for (std::size_t i = 0; i < n; ++i)
      f[i] = num_at(L, 1, i), a[i] = num_at(L, 2, i);
    const auto [pf, pa] = peakfreq(f.data(), a.data(), n);
    lua_pushnumber(L, pf);
    lua_pushnumber(L, pa);
    return 2;
  });
}

// Events and time ------------------------------------------------------------
int l_peaks(lua_State *L) {
  const double delta = req_num(L, "delta"), period = opt_period(L);
  return guard(L, [&] { return new_ud<Obj<Peaks>>(L, Peaks(delta, period)), 1; });
}

int l_schmitt(lua_State *L) {
  const double lo = req_num(L, "lo"), hi = req_num(L, "hi"), period = opt_period(L);
  return guard(L, [&] { return new_ud<Obj<Schmitt>>(L, Schmitt(lo, hi, period)), 1; });
}

int l_zerocross(lua_State *L) {
  const double level = opt_num(L, "level", 0), h = opt_num(L, "hyst", 0),
               period = opt_period(L);
  if (!(h >= 0))
    opt_error(L, "hyst", "must be >= 0");
  return guard(L, [&] {
    return new_ud<Obj<Schmitt>>(L, Schmitt(level - h, level + h, period)), 1;
  });
}

int l_time(lua_State *L) {
  if (lua_type(L, 1) == LUA_TNUMBER) {
    lua_pushnumber(L, lua_tonumber(L, 1));
  } else if (lua_type(L, 1) == LUA_TSTRING) {
    if (const auto t = parse_iso8601(lua_tostring(L, 1)))
      lua_pushnumber(L, *t);
    else
      lua_pushnil(L);
  } else {
    lua_pushnil(L);
  }
  return 1;
}

int l_rate(lua_State *L) {
  const double alpha = opt_num(L, "alpha", 0.05);
  return guard(L, [&] { return new_ud<RateObj>(L, RateObj{Rate(alpha)}), 1; });
}

int m_rate_push(lua_State *L) {
  RateObj *o = self<RateObj>(L);
  return lua_pushnumber(L, o->r.push(req_time(L, 2))), 1;
}

template <double (Rate::*F)() const> int m_rate_get(lua_State *L) {
  return lua_pushnumber(L, (self<RateObj>(L)->r.*F)()), 1;
}

int m_rate_reset(lua_State *L) {
  RateObj *o = self<RateObj>(L);
  o->r = Rate(o->r.alpha());
  return 0;
}

int l_resample(lua_State *L) {
  static const char *const methods[] = {"linear", "hold", nullptr};
  const double fs = req_num(L, "fs"), maxgap = opt_num(L, "maxgap", 1000);
  const bool linear = opt_enum(L, "method", 0, methods) == 0;
  return guard(L, [&] {
    return new_ud<ResObj>(L, Resampler(fs, linear, maxgap)), 1;
  });
}

int m_res_push(lua_State *L) {
  ResObj *o = self<ResObj>(L);
  const double t = req_time(L, 3);
  const Shape s = read_input(L, 2, o->in);
  if (!(s == o->shape)) {
    o->shape = s;
    o->rs.reset();
  }
  o->ts.clear();
  o->xs.clear();
  o->rs.push(t, o->in.data(), s.n(), o->ts, o->xs);
  if (o->ts.empty())
    return lua_pushnil(L), 1;
  lua_createtable(L, 0, 2);
  push_array(L, o->ts.data(), o->ts.size());
  lua_setfield(L, -2, "t");
  lua_createtable(L, int(o->ts.size()), 0);
  for (std::size_t i = 0; i < o->ts.size(); ++i) {
    push_shaped(L, s, o->xs.data() + i * s.n());
    lua_rawseti(L, -2, lua_Integer(i + 1));
  }
  lua_setfield(L, -2, "x");
  return 1;
}

int m_res_reset(lua_State *L) {
  ResObj *o = self<ResObj>(L);
  o->rs.reset();
  o->shape = {};
  return 0;
}

// Vector helpers -------------------------------------------------------------
int l_norm(lua_State *L) {
  const std::size_t n = check_numbers(L, 1);
  double s = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double v = num_at(L, 1, i);
    s += v * v;
  }
  return lua_pushnumber(L, std::sqrt(s)), 1;
}

int l_dot(lua_State *L) {
  const std::size_t n = check_numbers(L, 1);
  luaL_argcheck(L, check_numbers(L, 2) == n, 2, "lengths differ");
  double s = 0;
  for (std::size_t i = 0; i < n; ++i)
    s += num_at(L, 1, i) * num_at(L, 2, i);
  return lua_pushnumber(L, s), 1;
}

int l_cross(lua_State *L) {
  luaL_argcheck(L, check_numbers(L, 1) == 3, 1, "3-vector expected");
  luaL_argcheck(L, check_numbers(L, 2) == 3, 2, "3-vector expected");
  double a[3], b[3];
  for (std::size_t i = 0; i < 3; ++i)
    a[i] = num_at(L, 1, i), b[i] = num_at(L, 2, i);
  const double c[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                       a[0] * b[1] - a[1] * b[0]};
  push_array(L, c, 3);
  return 1;
}

// Three-phase ---------------------------------------------------------------
std::array<double, 3> read3(lua_State *L, int arg) {
  luaL_argcheck(L, check_numbers(L, arg) == 3, arg, "3-vector expected");
  return {num_at(L, arg, 0), num_at(L, arg, 1), num_at(L, arg, 2)};
}

bool opt_power(lua_State *L, int arg) {
  static const char *const modes[] = {"amplitude", "power", nullptr};
  return luaL_checkoption(L, arg, "amplitude", modes) == 1;
}

template <bool Inverse> int l_clarke(lua_State *L) {
  const auto x = read3(L, 1);
  const bool pi = opt_power(L, 2);
  const auto y = Inverse ? iclarke(x[0], x[1], x[2], pi) : clarke(x[0], x[1], x[2], pi);
  push_array(L, y.data(), 3);
  return 1;
}

template <bool Inverse> int l_park(lua_State *L) {
  const auto x = read3(L, 1);
  const double th = luaL_checknumber(L, 2);
  const bool pi = opt_power(L, 3);
  const auto y = Inverse ? ipark(x[0], x[1], x[2], th, pi) : park(x[0], x[1], x[2], th, pi);
  push_array(L, y.data(), 3);
  return 1;
}

int l_pq(lua_State *L) {
  const auto v = read3(L, 1), i = read3(L, 2);
  const auto [p, q] = pq(v.data(), i.data());
  lua_pushnumber(L, p);
  lua_pushnumber(L, q);
  return 2;
}

const char *const kLayouts[] = {"phases", "samples", nullptr};

// Reads one sample (array of nch) or a chunk (matrix nch x N, or N x nch with
// samples layout) into `in` as N consecutive samples of nch values. Returns N.
std::size_t read_block(lua_State *L, int arg, std::vector<double> &in, std::size_t nch,
                       bool samples) {
  const Shape s = read_input(L, arg, in);
  if (s.kind == Shape::array && s.cols == nch)
    return 1;
  if (s.kind == Shape::matrix && samples && s.cols == nch)
    return s.rows;
  if (s.kind == Shape::matrix && !samples && s.rows == nch) {
    // transpose phases x N to N x phases, in place through the tail
    const std::size_t n = s.cols;
    in.resize(2 * nch * n);
    for (std::size_t j = 0; j < n; ++j)
      for (std::size_t k = 0; k < nch; ++k)
        in[nch * n + j * nch + k] = in[k * n + j];
    std::copy(in.begin() + std::ptrdiff_t(nch * n), in.end(), in.begin());
    in.resize(nch * n);
    return n;
  }
  luaL_argerror(L, arg,
                samples ? lua_pushfstring(L, "%d values or an N x %d matrix expected",
                                          int(nch), int(nch))
                        : lua_pushfstring(L, "%d values or a %d x N matrix (one row per phase) expected",
                                          int(nch), int(nch)));
  return 0;
}

struct PllObj {
  PllObj(double fs, double f0, double bw) : p(fs, f0, bw), fs(fs), f0(f0), bw(bw) {}
  Pll p;
  double fs, f0, bw;
  bool samples = false, any = false;
  std::vector<double> in;
};

struct GridObj {
  explicit GridObj(const GridConfig &c) : g(c) {}
  Grid g;
  bool samples = false;
  std::vector<double> in, ip, iq;
};

template <> constexpr const char *kName<PllObj> = "sig.pll";
template <> constexpr const char *kName<GridObj> = "sig.grid";

int l_pll(lua_State *L) {
  const double fs = req_num(L, "fs"), f0 = opt_num(L, "f0", 50), bw = opt_num(L, "bw", 20);
  const bool samples = opt_enum(L, "layout", 0, kLayouts) == 1;
  return guard(L, [&] {
    new_ud<PllObj>(L, fs, f0, bw)->samples = samples;
    return 1;
  });
}

int m_pll_push(lua_State *L) {
  PllObj *o = self<PllObj>(L);
  const std::size_t n = read_block(L, 2, o->in, 3, o->samples);
  for (std::size_t j = 0; j < n; ++j)
    o->p.push(o->in[3 * j], o->in[3 * j + 1], o->in[3 * j + 2]);
  o->any = true;
  lua_pushnumber(L, o->p.freq());
  return 1;
}

template <double (Pll::*F)() const> int m_pll_get(lua_State *L) {
  PllObj *o = self<PllObj>(L);
  if (!o->any)
    return lua_pushnil(L), 1;
  lua_pushnumber(L, (o->p.*F)());
  return 1;
}

int m_pll_reset(lua_State *L) {
  PllObj *o = self<PllObj>(L);
  o->p = Pll(o->fs, o->f0, o->bw);
  o->any = false;
  return 0;
}

int l_grid(lua_State *L) {
  GridConfig c;
  c.fs = req_num(L, "fs");
  c.f0 = opt_num(L, "f0", 50);
  c.vnom = opt_num(L, "vnom", NAN);
  c.currents = opt_bool(L, "currents", false);
  c.harmonics = int(opt_count(L, "harmonics", 40));
  c.hwin = has_opt(L, "hwin") ? int(opt_count(L, "hwin", 1)) : 0;
  c.bw = opt_num(L, "bw", 20);
  c.sag = opt_num(L, "sag", c.sag);
  c.swell = opt_num(L, "swell", c.swell);
  c.interruption = opt_num(L, "interruption", c.interruption);
  c.hyst = opt_num(L, "hyst", c.hyst);
  const bool samples = opt_enum(L, "layout", 0, kLayouts) == 1;
  return guard(L, [&] {
    new_ud<GridObj>(L, c)->samples = samples;
    return 1;
  });
}

int m_grid_push(lua_State *L) {
  GridObj *o = self<GridObj>(L);
  const double t = opt_time(L, 3);
  const bool cur = o->g.config().currents;
  const std::size_t nch = cur ? 6 : 3;
  const std::size_t n = read_block(L, 2, o->in, nch, o->samples);
  if (cur) {
    o->ip.resize(n);
    o->iq.resize(n);
  }
  const double T = 1 / o->g.config().fs;
  bool done = false;
  for (std::size_t j = 0; j < n; ++j) {
    const double *x = o->in.data() + nch * j;
    done = o->g.push(x, cur ? x + 3 : nullptr, std::isnan(t) ? t : t + double(j) * T) || done;
    if (cur)
      std::tie(o->ip[j], o->iq[j]) = pq(x, x + 3);
  }
  lua_pushboolean(L, done);
  return 1;
}

void set_num(lua_State *L, const char *k, double v) {
  lua_pushnumber(L, v);
  lua_setfield(L, -2, k);
}

void set_arr(lua_State *L, const char *k, const std::array<double, 3> &v) {
  push_array(L, v.data(), 3);
  lua_setfield(L, -2, k);
}

// Magnitudes and angles (degrees) of phasors, sequence magnitudes and
// unbalance (percent), with prefix "v_" or "i_".
void set_phasors(lua_State *L, const char *pre, const std::array<cplx, 3> &ph,
                 const std::array<cplx, 3> &seq) {
  char k[16];
  std::array<double, 3> mag, ang, sm;
  for (int i = 0; i < 3; ++i) {
    mag[i] = std::abs(ph[i]);
    ang[i] = std::arg(ph[i]) * 180 / std::numbers::pi;
    sm[i] = std::abs(seq[i]);
  }
  std::snprintf(k, sizeof k, "%smag", pre), set_arr(L, k, mag);
  std::snprintf(k, sizeof k, "%sang", pre), set_arr(L, k, ang);
  std::snprintf(k, sizeof k, "%sseq", pre), set_arr(L, k, sm);
  std::snprintf(k, sizeof k, "%sunb", pre), set_num(L, k, sm[1] > 0 ? 100 * sm[2] / sm[1] : NAN);
  std::snprintf(k, sizeof k, "%sunb0", pre), set_num(L, k, sm[1] > 0 ? 100 * sm[0] / sm[1] : NAN);
}

int m_grid_get(lua_State *L) {
  const GridObj *o = self<GridObj>(L);
  const GridResult &r = o->g.result();
  if (r.cycles == 0)
    return lua_pushnil(L), 1;
  lua_createtable(L, 0, 40);
  set_num(L, "t", r.t);
  set_num(L, "f", r.f);
  set_num(L, "rocof", r.rocof);
  lua_pushboolean(L, r.locked);
  lua_setfield(L, -2, "locked");
  lua_pushstring(L, r.rotation > 0 ? "abc" : "acb");
  lua_setfield(L, -2, "rotation");
  lua_pushinteger(L, lua_Integer(r.cycles));
  lua_setfield(L, -2, "cycles");
  set_arr(L, "v_rms", r.vrms);
  set_arr(L, "v_ll", r.vll);
  set_arr(L, "urms_half", r.urms_half);
  set_phasors(L, "v_", r.v1, r.vseq);
  if (r.hwindows)
    set_arr(L, "v_thd", r.vthd);
  if (o->g.config().currents) {
    set_arr(L, "i_rms", r.irms);
    set_phasors(L, "i_", r.i1, r.iseq);
    if (r.hwindows)
      set_arr(L, "i_thd", r.ithd);
    set_arr(L, "p", r.p);
    set_arr(L, "q", r.q);
    set_arr(L, "s", r.s);
    set_arr(L, "pf", r.pf);
    set_arr(L, "dpf", r.dpf);
    set_num(L, "p_tot", r.ptot);
    set_num(L, "q_tot", r.qtot);
    set_num(L, "s_tot", r.stot);
    set_num(L, "pf_tot", r.pftot);
  }
  return 1;
}

int m_grid_harmonics(lua_State *L) {
  const GridObj *o = self<GridObj>(L);
  const GridResult &r = o->g.result();
  if (r.hwindows == 0)
    return lua_pushnil(L), 1;
  const int H = o->g.config().harmonics;
  lua_createtable(L, 0, 2);
  for (int w = 0; w < (o->g.config().currents ? 2 : 1); ++w) {
    lua_createtable(L, 3, 0);
    for (int k = 0; k < 3; ++k) {
      push_array(L, (w ? r.ih[k] : r.vh[k]) + 1, std::size_t(H));
      lua_rawseti(L, -2, k + 1);
    }
    lua_setfield(L, -2, w ? "i" : "v");
  }
  return 1;
}

int m_grid_events(lua_State *L) {
  GridObj *o = self<GridObj>(L);
  auto &ev = o->g.events();
  static const char *const types[] = {"sag", "swell", "interruption"};
  lua_createtable(L, int(ev.size()), 0);
  for (std::size_t i = 0; i < ev.size(); ++i) {
    const GridEvent &e = ev[i];
    lua_createtable(L, 0, 5);
    lua_pushstring(L, types[e.type]);
    lua_setfield(L, -2, "type");
    set_num(L, "t", e.t);
    set_num(L, "duration", e.duration);
    set_num(L, "extreme", e.extreme);
    char ph[4] = "";
    for (int k = 0, j = 0; k < 3; ++k)
      if (e.phases & (1u << k))
        ph[j++] = char('a' + k);
    lua_pushstring(L, ph);
    lua_setfield(L, -2, "phases");
    lua_rawseti(L, -2, lua_Integer(i + 1));
  }
  ev.clear();
  return 1;
}

int m_grid_inst(lua_State *L) {
  const GridObj *o = self<GridObj>(L);
  if (o->ip.empty())
    return lua_pushnil(L), 1;
  lua_createtable(L, 0, 2);
  push_array(L, o->ip.data(), o->ip.size());
  lua_setfield(L, -2, "p");
  push_array(L, o->iq.data(), o->iq.size());
  lua_setfield(L, -2, "q");
  return 1;
}

int m_grid_reset(lua_State *L) {
  GridObj *o = self<GridObj>(L);
  o->g.reset();
  o->ip.clear();
  o->iq.clear();
  return 0;
}

// Adaptive filters and linear algebra -----------------------------------------
// LMS and RLS: push(x, d), x a number (tapped delay line of n samples, newest
// first) or an array of n regressors; returns the a-priori prediction and error.
template <class T> struct AdaptObj {
  AdaptObj(T filt, std::size_t n) : f(std::move(filt)), line(n, 0.0) {}
  T f;
  std::vector<double> in, line;
};
template <> constexpr const char *kName<AdaptObj<Lms>> = "sig.lms";

template <class T> int m_adapt_push(lua_State *L) {
  auto *o = self<AdaptObj<T>>(L);
  const double d = luaL_checknumber(L, 3);
  luaL_argcheck(L, std::isfinite(d), 3, "finite number expected");
  const double *phi;
  if (lua_type(L, 2) == LUA_TNUMBER) {
    const double x = lua_tonumber(L, 2);
    luaL_argcheck(L, std::isfinite(x), 2, "finite number expected");
    std::copy_backward(o->line.begin(), o->line.end() - 1, o->line.end());
    o->line[0] = x;
    phi = o->line.data();
  } else {
    const Shape s = read_input(L, 2, o->in);
    if (s.kind != Shape::array || s.cols != o->line.size())
      return luaL_argerror(L, 2, lua_pushfstring(L, "number or array of %d values expected",
                                                 int(o->line.size())));
    phi = o->in.data();
  }
  lua_pushnumber(L, o->f.push(phi, d));
  lua_pushnumber(L, o->f.error());
  return 2;
}

template <class T> int m_adapt_weights(lua_State *L) {
  const auto &w = self<AdaptObj<T>>(L)->f.weights();
  push_array(L, w.data(), std::size_t(w.size()));
  return 1;
}

template <class T> int m_adapt_error(lua_State *L) {
  const double e = self<AdaptObj<T>>(L)->f.error();
  return std::isnan(e) ? (lua_pushnil(L), 1) : (lua_pushnumber(L, e), 1);
}

template <class T> int m_adapt_reset(lua_State *L) {
  auto *o = self<AdaptObj<T>>(L);
  o->f.reset();
  std::fill(o->line.begin(), o->line.end(), 0.0);
  return 0;
}

int l_lms(lua_State *L) {
  const std::size_t n = opt_count(L, "n", NAN);
  const double mu = opt_num(L, "mu", 0.5);
  const bool norm = opt_bool(L, "normalized", true);
  return guard(L, [&] { return new_ud<AdaptObj<Lms>>(L, Lms(n, mu, norm), n), 1; });
}

// c: coefficients c_0..c_deg (ascending powers); x: number or array.
int l_polyval(lua_State *L) {
  const std::size_t nc = check_numbers(L, 1);
  luaL_argcheck(L, nc > 0, 1, "coefficients expected");
  auto horner = [&](double x) {
    double y = 0;
    for (std::size_t k = nc; k-- > 0;) y = y * x + num_at(L, 1, k);
    return y;
  };
  if (lua_type(L, 2) == LUA_TNUMBER)
    return lua_pushnumber(L, horner(lua_tonumber(L, 2))), 1;
  const std::size_t n = check_numbers(L, 2);
  lua_createtable(L, int(n), 0);
  for (std::size_t i = 0; i < n; ++i) {
    lua_pushnumber(L, horner(num_at(L, 2, i)));
    lua_rawseti(L, -2, lua_Integer(i + 1));
  }
  return 1;
}

#ifdef SIGLUA_HAS_EIGEN
using RMat = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

// Lua-owned scratch memory: nothing leaks when a Lua error longjmps.
double *scratch(lua_State *L, std::size_t n) {
  return static_cast<double *>(lua_newuserdatauv(L, std::max<std::size_t>(n, 1) * sizeof(double), 0));
}

// A matrix (table of equal rows), an array (a column vector: vec) or a number
// (1 x 1). d == nullptr: absent (only for options).
struct MatArg {
  const double *d = nullptr;
  int rows = 0, cols = 0;
  bool vec = false;
  Eigen::Map<const RMat> map() const { return {d, rows, cols}; }
  Vec v() const { return Eigen::Map<const Vec>(d, rows * cols); }
};

// Reads the value at `idx` (copied row-major into a scratch userdata left on
// the stack). Errors name option `key` if given, else argument idx.
MatArg read_mat(lua_State *L, int idx, const char *key = nullptr) {
  idx = lua_absindex(L, idx);
  auto fail = [&](const char *msg) {
    if (key) opt_error(L, key, msg);
    luaL_argerror(L, idx, msg);
  };
  auto num = [&](int tbl, lua_Integer i) {
    lua_rawgeti(L, tbl, i);
    int isnum;
    const double v = lua_tonumberx(L, -1, &isnum);
    lua_pop(L, 1);
    if (!isnum || v != v) fail("must hold numbers (no NaN)");
    return v;
  };
  if (lua_type(L, idx) == LUA_TNUMBER) {
    double *d = scratch(L, 1);
    d[0] = lua_tonumber(L, idx);
    if (d[0] != d[0]) fail("NaN value");
    return {d, 1, 1, false};
  }
  if (!lua_istable(L, idx)) fail("matrix, array or number expected");
  const int r = int(lua_rawlen(L, idx));
  if (r == 0) fail("empty table");
  if (lua_rawgeti(L, idx, 1) == LUA_TTABLE) {
    const int c = int(lua_rawlen(L, -1));
    lua_pop(L, 1);
    if (c == 0) fail("empty matrix row");
    double *d = scratch(L, std::size_t(r) * std::size_t(c));
    for (int i = 0; i < r; ++i) {
      if (lua_rawgeti(L, idx, i + 1) != LUA_TTABLE || int(lua_rawlen(L, -1)) != c)
        fail("matrix rows must be arrays of equal length");
      const int row = lua_gettop(L);
      for (int j = 0; j < c; ++j) d[i * c + j] = num(row, j + 1);
      lua_pop(L, 1);
    }
    return {d, r, c, false};
  }
  lua_pop(L, 1);
  double *d = scratch(L, std::size_t(r));
  for (int i = 0; i < r; ++i) d[i] = num(idx, i + 1);
  return {d, r, 1, true};
}

// Option `key` of the table at `tbl`: absent → d == nullptr.
MatArg opt_mat(lua_State *L, int tbl, const char *key, bool required) {
  if (lua_getfield(L, tbl, key) == LUA_TNIL) {
    lua_pop(L, 1);
    if (required) opt_error(L, key, "is required");
    return {};
  }
  return read_mat(L, -1, key); // leaves the value and its scratch on the stack
}

// Row-major r x c as a table of rows, or as an array when vec (c == 1).
void push_mat(lua_State *L, const double *d, int r, int c, bool vec = false) {
  if (vec) return push_array(L, d, std::size_t(r) * std::size_t(c));
  lua_createtable(L, r, 0);
  for (int i = 0; i < r; ++i) {
    push_array(L, d + std::size_t(i) * std::size_t(c), std::size_t(c));
    lua_rawseti(L, -2, i + 1);
  }
}

Eigen::Map<RMat> out_map(double *d, int r, int c) { return {d, r, c}; }

int check_square(lua_State *L, const MatArg &a, int arg) {
  if (a.rows != a.cols)
    luaL_argerror(L, arg, lua_pushfstring(L, "square matrix expected, got %d x %d", a.rows, a.cols));
  return a.rows;
}

void check_rows(lua_State *L, const MatArg &a, const MatArg &b, int arg) {
  if (a.rows != b.rows)
    luaL_argerror(L, arg, lua_pushfstring(L, "%d rows expected, got %d", a.rows, b.rows));
}

int l_mul(lua_State *L) {
  const MatArg a = read_mat(L, 1), b = read_mat(L, 2);
  if (a.cols != b.rows)
    return luaL_argerror(L, 2, lua_pushfstring(L, "%d rows expected (A is %d x %d), got %d",
                                               a.cols, a.rows, a.cols, b.rows));
  double *out = scratch(L, std::size_t(a.rows) * std::size_t(b.cols));
  guard(L, [&] { return out_map(out, a.rows, b.cols).noalias() = a.map() * b.map(), 0; });
  push_mat(L, out, a.rows, b.cols, b.vec);
  return 1;
}

int l_transpose(lua_State *L) {
  const MatArg a = read_mat(L, 1);
  double *out = scratch(L, std::size_t(a.rows) * std::size_t(a.cols));
  out_map(out, a.cols, a.rows) = a.map().transpose();
  push_mat(L, out, a.cols, a.rows);
  return 1;
}

int l_solve(lua_State *L) {
  const MatArg a = read_mat(L, 1), b = read_mat(L, 2);
  const int n = check_square(L, a, 1);
  check_rows(L, a, b, 2);
  double *out = scratch(L, std::size_t(n) * std::size_t(b.cols));
  bool ok = false;
  guard(L, [&] {
    Eigen::FullPivLU<Mat> lu(a.map());
    if ((ok = lu.isInvertible())) out_map(out, n, b.cols) = lu.solve(Mat(b.map()));
    return 0;
  });
  if (!ok) return lua_pushnil(L), 1;
  push_mat(L, out, n, b.cols, b.vec);
  return 1;
}

int l_inv(lua_State *L) {
  const MatArg a = read_mat(L, 1);
  const int n = check_square(L, a, 1);
  double *out = scratch(L, std::size_t(n) * std::size_t(n));
  bool ok = false;
  guard(L, [&] {
    Eigen::FullPivLU<Mat> lu(a.map());
    if ((ok = lu.isInvertible())) out_map(out, n, n) = lu.inverse();
    return 0;
  });
  if (!ok) return lua_pushnil(L), 1;
  push_mat(L, out, n, n);
  return 1;
}

int l_det(lua_State *L) {
  const MatArg a = read_mat(L, 1);
  check_square(L, a, 1);
  double det = 0;
  guard(L, [&] { return det = Eigen::FullPivLU<Mat>(a.map()).determinant(), 0; });
  lua_pushnumber(L, det);
  return 1;
}

int l_lstsq(lua_State *L) {
  const MatArg a = read_mat(L, 1), b = read_mat(L, 2);
  check_rows(L, a, b, 2);
  double *out = scratch(L, std::size_t(a.cols) * std::size_t(b.cols));
  guard(L, [&] {
    Eigen::CompleteOrthogonalDecomposition<Mat> cod(a.map());
    out_map(out, a.cols, b.cols) = cod.solve(Mat(b.map()));
    return 0;
  });
  push_mat(L, out, a.cols, b.cols, b.vec);
  return 1;
}

int l_chol(lua_State *L) {
  const MatArg a = read_mat(L, 1);
  const int n = check_square(L, a, 1);
  double *out = scratch(L, std::size_t(n) * std::size_t(n));
  bool ok = false;
  guard(L, [&] {
    Eigen::LLT<Mat> llt(a.map());
    if ((ok = llt.info() == Eigen::Success)) out_map(out, n, n) = Mat(llt.matrixL());
    return 0;
  });
  if (!ok) return lua_pushnil(L), 1;
  push_mat(L, out, n, n);
  return 1;
}

int l_svd(lua_State *L) {
  const MatArg a = read_mat(L, 1);
  const int r = a.rows, c = a.cols, k = std::min(r, c);
  double *u = scratch(L, std::size_t(r) * std::size_t(k)), *s = scratch(L, std::size_t(k)),
         *v = scratch(L, std::size_t(c) * std::size_t(k));
  guard(L, [&] {
    Eigen::BDCSVD<Mat> svd(a.map(), Eigen::ComputeThinU | Eigen::ComputeThinV);
    out_map(u, r, k) = svd.matrixU();
    Eigen::Map<Vec>(s, k) = svd.singularValues();
    out_map(v, c, k) = svd.matrixV();
    return 0;
  });
  lua_createtable(L, 0, 3);
  push_mat(L, u, r, k);
  lua_setfield(L, -2, "u");
  push_array(L, s, std::size_t(k));
  lua_setfield(L, -2, "s");
  push_mat(L, v, c, k);
  lua_setfield(L, -2, "v");
  return 1;
}

// Symmetric input: real values ascending, orthonormal vectors (columns).
// Otherwise the general solver: values and vectors as real parts, with
// values_im, vectors_im when any eigenvalue is complex.
int l_eig(lua_State *L) {
  const MatArg a = read_mat(L, 1);
  const int n = check_square(L, a, 1);
  const std::size_t nn = std::size_t(n) * std::size_t(n);
  double *vr = scratch(L, std::size_t(n)), *vi = scratch(L, std::size_t(n)),
         *Vr = scratch(L, nn), *Vi = scratch(L, nn);
  bool cplx_vals = false;
  guard(L, [&] {
    const auto A = a.map();
    const double scale = std::max(1.0, A.cwiseAbs().maxCoeff());
    if ((A - A.transpose()).cwiseAbs().maxCoeff() <= 1e-12 * scale) {
      Eigen::SelfAdjointEigenSolver<Mat> es(A);
      Eigen::Map<Vec>(vr, n) = es.eigenvalues();
      out_map(Vr, n, n) = es.eigenvectors();
    } else {
      Eigen::EigenSolver<Mat> es(A);
      Eigen::Map<Vec>(vr, n) = es.eigenvalues().real();
      Eigen::Map<Vec>(vi, n) = es.eigenvalues().imag();
      out_map(Vr, n, n) = es.eigenvectors().real();
      out_map(Vi, n, n) = es.eigenvectors().imag();
      cplx_vals = Eigen::Map<Vec>(vi, n).cwiseAbs().maxCoeff() > 0;
    }
    return 0;
  });
  lua_createtable(L, 0, 4);
  push_array(L, vr, std::size_t(n));
  lua_setfield(L, -2, "values");
  push_mat(L, Vr, n, n);
  lua_setfield(L, -2, "vectors");
  if (cplx_vals) {
    push_array(L, vi, std::size_t(n));
    lua_setfield(L, -2, "values_im");
    push_mat(L, Vi, n, n);
    lua_setfield(L, -2, "vectors_im");
  }
  return 1;
}

int l_polyfit(lua_State *L) {
  const MatArg x = read_mat(L, 1), y = read_mat(L, 2);
  luaL_argcheck(L, x.vec, 1, "array expected");
  luaL_argcheck(L, y.vec && y.rows == x.rows, 2, "array of the same length as x expected");
  const lua_Integer deg = luaL_checkinteger(L, 3);
  luaL_argcheck(L, deg >= 0 && deg <= 20, 3, "degree must be in 0..20");
  luaL_argcheck(L, x.rows > deg, 3, "need more points than the degree");
  double *out = scratch(L, std::size_t(deg + 1));
  guard(L, [&] {
    const auto c = polyfit(x.d, y.d, std::size_t(x.rows), int(deg));
    std::copy(c.begin(), c.end(), out);
    return 0;
  });
  push_array(L, out, std::size_t(deg + 1));
  return 1;
}

template <> constexpr const char *kName<AdaptObj<Rls>> = "sig.rls";

int l_rls(lua_State *L) {
  const std::size_t n = opt_count(L, "n", NAN);
  const double lambda = opt_num(L, "lambda", 0.99), delta = opt_num(L, "delta", 100);
  return guard(L, [&] { return new_ud<AdaptObj<Rls>>(L, Rls(n, lambda, delta), n), 1; });
}

struct KalmanObj {
  explicit KalmanObj(Kalman kf) : k(std::move(kf)) {}
  Kalman k;
  std::vector<double> in, u;
};
template <> constexpr const char *kName<KalmanObj> = "sig.kalman";

int l_kalman(lua_State *L) {
  luaL_checktype(L, 1, LUA_TTABLE);
  const MatArg F = opt_mat(L, 1, "F", true), H = opt_mat(L, 1, "H", true),
               Q = opt_mat(L, 1, "Q", true), R = opt_mat(L, 1, "R", true),
               x0 = opt_mat(L, 1, "x0", false), P0 = opt_mat(L, 1, "P0", false),
               B = opt_mat(L, 1, "B", false);
  return guard(L, [&] {
    Kalman k(F.map(), H.map(), Q.map(), R.map(), x0.d ? x0.v() : Vec(),
             P0.d ? Mat(P0.map()) : Mat(), B.d ? Mat(B.map()) : Mat());
    return new_ud<KalmanObj>(L, std::move(k)), 1;
  });
}

// A vector result: a number when it has one value.
void push_vec(lua_State *L, const Vec &v) {
  if (v.size() == 1) return lua_pushnumber(L, v[0]);
  push_array(L, v.data(), std::size_t(v.size()));
}

// Reads `arg` (number or array) into buf, which must get `n` values.
const double *read_vec(lua_State *L, int arg, std::vector<double> &buf, int n, const char *what) {
  const Shape s = read_input(L, arg, buf);
  if (s.kind == Shape::matrix || int(buf.size()) != n)
    luaL_argerror(L, arg, lua_pushfstring(L, "%d %s expected", n, what));
  return buf.data();
}

const double *read_u(lua_State *L, KalmanObj *o, int arg) {
  if (lua_isnoneornil(L, arg)) return nullptr;
  if (o->k.p() == 0) luaL_argerror(L, arg, "no control input: the filter has no B");
  return read_vec(L, arg, o->u, o->k.p(), "control values");
}

int m_kalman_push(lua_State *L) {
  KalmanObj *o = self<KalmanObj>(L);
  const double *z = lua_isnoneornil(L, 2) ? nullptr : read_vec(L, 2, o->in, o->k.m(), "measurements");
  const double *u = read_u(L, o, 3);
  guard(L, [&] {
    o->k.predict(u);
    if (z) o->k.update(z);
    return 0;
  }, 0);
  push_vec(L, o->k.state());
  return 1;
}

int m_kalman_predict(lua_State *L) {
  KalmanObj *o = self<KalmanObj>(L);
  const double *u = read_u(L, o, 2);
  o->k.predict(u);
  push_vec(L, o->k.state());
  return 1;
}

int m_kalman_update(lua_State *L) {
  KalmanObj *o = self<KalmanObj>(L);
  const double *z = read_vec(L, 2, o->in, o->k.m(), "measurements");
  guard(L, [&] { return o->k.update(z), 0; }, 0);
  push_vec(L, o->k.state());
  return 1;
}

int m_kalman_state(lua_State *L) { return push_vec(L, self<KalmanObj>(L)->k.state()), 1; }

int m_kalman_cov(lua_State *L) {
  const Mat &P = self<KalmanObj>(L)->k.cov();
  lua_createtable(L, int(P.rows()), 0);
  for (int i = 0; i < P.rows(); ++i) {
    lua_createtable(L, int(P.cols()), 0);
    for (int j = 0; j < P.cols(); ++j) {
      lua_pushnumber(L, P(i, j));
      lua_rawseti(L, -2, j + 1);
    }
    lua_rawseti(L, -2, i + 1);
  }
  return 1;
}

int m_kalman_innovation(lua_State *L) {
  const Kalman &k = self<KalmanObj>(L)->k;
  if (!k.updated()) return lua_pushnil(L), 1;
  return push_vec(L, k.innovation()), 1;
}

int m_kalman_nis(lua_State *L) {
  const Kalman &k = self<KalmanObj>(L)->k;
  if (!k.updated()) return lua_pushnil(L), 1;
  return lua_pushnumber(L, k.nis()), 1;
}

// set{F=, H=, Q=, R=, B=}: replaces model matrices (same sizes).
int m_kalman_set(lua_State *L) {
  KalmanObj *o = self<KalmanObj>(L);
  luaL_checktype(L, 2, LUA_TTABLE);
  const MatArg F = opt_mat(L, 2, "F", false), H = opt_mat(L, 2, "H", false),
               Q = opt_mat(L, 2, "Q", false), R = opt_mat(L, 2, "R", false),
               B = opt_mat(L, 2, "B", false);
  guard(L, [&] {
    if (F.d) o->k.set_F(F.map());
    if (H.d) o->k.set_H(H.map());
    if (Q.d) o->k.set_Q(Q.map());
    if (R.d) o->k.set_R(R.map());
    if (B.d) o->k.set_B(B.map());
    return 0;
  }, 0);
  return 0;
}

int m_kalman_reset(lua_State *L) { return self<KalmanObj>(L)->k.reset(), 0; }
#endif // SIGLUA_HAS_EIGEN

} // namespace

extern "C" int luaopen_siglua(lua_State *L) {
  using S = Obj<Stats>;
  const luaL_Reg stats[] = {GET(S, "count", count), GET(S, "mean", mean),
                            GET(S, "var", var),     GET(S, "std", stdev),
                            GET(S, "min", min),     GET(S, "max", max),
                            GET(S, "skew", skew),   GET(S, "kurt", kurt),
                            GET(S, "rms", rms),     {nullptr, nullptr}};
  def_obj<S>(L, stats);
  using E = Obj<Ewma>;
  const luaL_Reg ewma[] = {GET(E, "mean", mean), GET(E, "var", var),
                           GET(E, "std", stdev), {nullptr, nullptr}};
  def_obj<E>(L, ewma);
  using M = MStatsObj;
  const luaL_Reg mstats[] = {
      GET(M, "count", count), GET(M, "mean", mean), GET(M, "var", var),
      GET(M, "std", stdev),   GET(M, "rms", rms),   GET(M, "min", min),
      GET(M, "max", max),     GET(M, "skew", skew), GET(M, "kurt", kurt),
      {"median", m_ms_median}, {"quantile", m_ms_quantile}, {nullptr, nullptr}};
  def_obj<M>(L, mstats);
  const luaL_Reg quantile[] = {{"push", m_quant_push},
                               {"get", m_quant_get},
                               {"count", m_quant_count},
                               {nullptr, nullptr}};
  def_obj<QuantObj>(L, quantile);
  using D = Obj<Drift>;
  const luaL_Reg drift[] = {GET(D, "count", count),    GET(D, "mean", mean),
                            GET(D, "std", stdev),      GET(D, "p", p),
                            GET(D, "drifted", drifted), {"restart", m_drift_restart},
                            {nullptr, nullptr}};
  def_obj<D>(L, drift);
  using C = Obj<Cusum>;
  const luaL_Reg cusum[] = {GET(C, "pos", pos), GET(C, "neg", neg),
                            GET(C, "target", target), {nullptr, nullptr}};
  def_obj<C>(L, cusum);
  const luaL_Reg cov[] = {{"push", m_cov_push},
                          {"reset", m_cov_reset},
                          {"count", m_cov_count},
                          {"mean", m_cov_mean},
                          {"cov", m_cov_matrix<false>},
                          {"corr", m_cov_matrix<true>},
                          {nullptr, nullptr}};
  def_obj<CovObj>(L, cov);

  def_obj<Obj<Lowpass1>>(L, nullptr);
  const luaL_Reg iir[] = {
      {"sos", m_iir_sos}, {"response", m_iir_response}, {nullptr, nullptr}};
  def_obj<IirObj>(L, iir);
  const luaL_Reg fir[] = {{"taps", m_fir_taps}, {nullptr, nullptr}};
  def_obj<Obj<Fir>>(L, fir);
  def_obj<Obj<Median>>(L, nullptr);
  using H = Obj<Hampel>;
  const luaL_Reg hampel[] = {GET(H, "outliers", outliers), {nullptr, nullptr}};
  def_obj<H>(L, hampel);
  def_obj<Obj<Deriv>>(L, nullptr);
  def_obj<Obj<Integ>>(L, nullptr);

  const luaL_Reg spec[] = {
      {"push", m_spec_push}, {"get", m_spec_get}, {nullptr, nullptr}};
  def_obj<SpecObj>(L, spec);
  using G = Obj<Goertzel>;
  const luaL_Reg goertzel[] = {GET(G, "amp", amp), GET(G, "phase", phase),
                               {nullptr, nullptr}};
  def_obj<G>(L, goertzel);
  const luaL_Reg autocorr[] = {
      {"push", m_ac_push}, {"get", m_ac_get}, {nullptr, nullptr}};
  def_obj<AcObj>(L, autocorr);

  using P = Obj<Peaks>;
  const luaL_Reg peaks[] = {GET(P, "peak", peak), GET(P, "peak_t", peak_t),
                            GET(P, "valley", valley),
                            GET(P, "valley_t", valley_t), {nullptr, nullptr}};
  def_obj<P>(L, peaks);
  using T = Obj<Schmitt>;
  const luaL_Reg schmitt[] = {GET(T, "state", state), GET(T, "edge", edge),
                              GET(T, "count", count), GET(T, "t", t),
                              GET(T, "freq", freq),   {nullptr, nullptr}};
  def_obj<T>(L, schmitt);
  const luaL_Reg rate[] = {{"push", m_rate_push},
                           {"reset", m_rate_reset},
                           {"fs", m_rate_get<&Rate::fs>},
                           {"dt", m_rate_get<&Rate::dt>},
                           {"jitter", m_rate_get<&Rate::jitter>},
                           {"count", m_rate_get<&Rate::count>},
                           {nullptr, nullptr}};
  def_obj<RateObj>(L, rate);
  const luaL_Reg res[] = {
      {"push", m_res_push}, {"reset", m_res_reset}, {nullptr, nullptr}};
  def_obj<ResObj>(L, res);
  const luaL_Reg pll[] = {{"push", m_pll_push},
                          {"reset", m_pll_reset},
                          {"theta", m_pll_get<&Pll::theta>},
                          {"freq", m_pll_get<&Pll::freq>},
                          {"amp", m_pll_get<&Pll::amp>},
                          {"amp_neg", m_pll_get<&Pll::amp_neg>},
                          {nullptr, nullptr}};
  def_obj<PllObj>(L, pll);
  const luaL_Reg grid[] = {{"push", m_grid_push},
                           {"reset", m_grid_reset},
                           {"get", m_grid_get},
                           {"harmonics", m_grid_harmonics},
                           {"events", m_grid_events},
                           {"inst", m_grid_inst},
                           {nullptr, nullptr}};
  def_obj<GridObj>(L, grid);
  const luaL_Reg lms[] = {{"push", m_adapt_push<Lms>},       {"weights", m_adapt_weights<Lms>},
                          {"error", m_adapt_error<Lms>},     {"reset", m_adapt_reset<Lms>},
                          {nullptr, nullptr}};
  def_obj<AdaptObj<Lms>>(L, lms);
#ifdef SIGLUA_HAS_EIGEN
  const luaL_Reg rls[] = {{"push", m_adapt_push<Rls>},       {"weights", m_adapt_weights<Rls>},
                          {"error", m_adapt_error<Rls>},     {"reset", m_adapt_reset<Rls>},
                          {nullptr, nullptr}};
  def_obj<AdaptObj<Rls>>(L, rls);
  const luaL_Reg kalman[] = {{"push", m_kalman_push},
                             {"predict", m_kalman_predict},
                             {"update", m_kalman_update},
                             {"state", m_kalman_state},
                             {"cov", m_kalman_cov},
                             {"innovation", m_kalman_innovation},
                             {"nis", m_kalman_nis},
                             {"set", m_kalman_set},
                             {"reset", m_kalman_reset},
                             {nullptr, nullptr}};
  def_obj<KalmanObj>(L, kalman);
#endif

  static const luaL_Reg funcs[] = {
      {"stats", l_stats},
      {"ewma", l_ewma},
      {"mstats", l_mstats},
      {"movavg", l_movavg},
      {"quantile", l_quantile},
      {"drift", l_drift},
      {"cusum", l_cusum},
      {"cov", l_cov},
      {"lowpass", l_lowpass<false>},
      {"highpass", l_lowpass<true>},
      {"butter", l_butter},
      {"notch", l_notch},
      {"sos", l_sos},
      {"fir", l_fir},
      {"fir_design", l_fir_design},
      {"median", l_median},
      {"hampel", l_hampel},
      {"savgol", l_savgol},
      {"deriv", l_timed<Deriv>},
      {"integ", l_timed<Integ>},
      {"fft", l_fft<false>},
      {"ifft", l_fft<true>},
      {"amp", l_amp},
      {"window", l_window},
      {"stft", l_spectrum<false>},
      {"welch", l_spectrum<true>},
      {"goertzel", l_goertzel},
      {"peakfreq", l_peakfreq},
      {"acf", l_acf<false>},
      {"pacf", l_acf<true>},
      {"autocorr", l_autocorr},
      {"peaks", l_peaks},
      {"schmitt", l_schmitt},
      {"zerocross", l_zerocross},
      {"time", l_time},
      {"rate", l_rate},
      {"resample", l_resample},
      {"norm", l_norm},
      {"dot", l_dot},
      {"cross", l_cross},
      {"clarke", l_clarke<false>},
      {"iclarke", l_clarke<true>},
      {"park", l_park<false>},
      {"ipark", l_park<true>},
      {"pq", l_pq},
      {"pll", l_pll},
      {"grid", l_grid},
      {"lms", l_lms},
      {"polyval", l_polyval},
      {nullptr, nullptr}};
  luaL_newlib(L, funcs);
#ifdef SIGLUA_HAS_EIGEN
  static const luaL_Reg linalg[] = {
      {"mul", l_mul},     {"transpose", l_transpose}, {"solve", l_solve},
      {"inv", l_inv},     {"det", l_det},             {"lstsq", l_lstsq},
      {"chol", l_chol},   {"svd", l_svd},             {"eig", l_eig},
      {"polyfit", l_polyfit}, {"rls", l_rls},         {"kalman", l_kalman},
      {nullptr, nullptr}};
  luaL_setfuncs(L, linalg, 0);
#endif
  lua_pushliteral(L, "0.1.0");
  lua_setfield(L, -2, "version");
  return 1;
}
