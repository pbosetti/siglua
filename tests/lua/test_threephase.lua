local function near(a, b, tol, msg)
  tol = tol or 1e-9
  assert(type(a) == "number" and math.abs(a - b) <= tol, (msg or "near") .. ": got " .. tostring(a) .. " expected " .. tostring(b))
end
local function fails(f, kws)
  local ok, err = pcall(f)
  assert(not ok, "expected an error")
  err = tostring(err):lower()
  for kw in kws:gmatch("[^|]+") do if err:find(kw, 1, true) then return end end
  error("error message lacks any of [" .. kws .. "]: " .. err)
end
local function arr(a, b, tol, msg)
  assert(#a == #b, (msg or "arr") .. ": length " .. #a .. " vs " .. #b)
  for i = 1, #a do near(a[i], b[i], tol, (msg or "arr") .. "[" .. i .. "]") end
end

local pi, s2, s3 = math.pi, math.sqrt(2), math.sqrt(3)
local D = 2 * pi / 3

-- transforms -----------------------------------------------------------------
local A, th = 3.5, 0.9
local abc = {A * math.cos(th), A * math.cos(th - D), A * math.cos(th + D)}
local c = sig.clarke(abc)
near(math.sqrt(c[1] ^ 2 + c[2] ^ 2), A, 1e-12, "clarke length")
near(c[3], 0, 1e-12, "clarke zero")
near(c[1], (2 * abc[1] - abc[2] - abc[3]) / 3, 1e-12, "alpha")
near(c[2], (abc[2] - abc[3]) / s3, 1e-12, "beta")
arr(sig.iclarke(c), abc, 1e-12, "iclarke")
local cp = sig.clarke({1, 2, 4}, "power")
near(cp[1], math.sqrt(2 / 3) * (1 - 1 - 2), 1e-12, "power alpha")
near(cp[2], (2 - 4) / s2, 1e-12, "power beta")
near(cp[3], 7 / s3, 1e-12, "power zero")
arr(sig.iclarke(cp, "power"), {1, 2, 4}, 1e-12, "iclarke power")
local d = sig.park(abc, th)
near(d[1], A, 1e-12, "park d"); near(d[2], 0, 1e-12, "park q")
arr(sig.ipark(d, th), abc, 1e-12, "ipark")
local dp = sig.park({1, -2, 0.5}, 0.4, "power")
arr(sig.ipark(dp, 0.4, "power"), {1, -2, 0.5}, 1e-12, "ipark power")
-- power-invariant transforms preserve the sum of squares
near(cp[1] ^ 2 + cp[2] ^ 2 + cp[3] ^ 2, 1 + 4 + 16, 1e-12, "power invariance")

local V, I, phi = 230, 12, 0.5
local v, i = {}, {}
for k = 1, 3 do
  v[k] = V * s2 * math.cos(th - (k - 1) * D)
  i[k] = I * s2 * math.cos(th - phi - (k - 1) * D)
end
local p, q = sig.pq(v, i)
near(p, 3 * V * I * math.cos(phi), 1e-9, "pq p")
near(q, 3 * V * I * math.sin(phi), 1e-9, "pq q")

fails(function() sig.clarke({1, 2}) end, "3-vector|expected")
fails(function() sig.clarke(1) end, "table|expected|array")
fails(function() sig.clarke({1, 2, 3}, "foo") end, "invalid option|foo")
fails(function() sig.park({1, 2, 3}) end, "number")
fails(function() sig.pq({1, 2, 3}, {1, 2}) end, "3-vector|expected")

-- signals --------------------------------------------------------------------
local fs, f = 10000, 50.3
local V1, I1, ph = 230, 10, math.pi / 6
local function sample(k)
  local t, x = k / fs, {}
  for c = 0, 2 do
    local a = 2 * pi * f * t - c * D
    x[c + 1] = V1 * s2 * (math.cos(a) + 0.04 * math.cos(3 * 2 * pi * f * t)) -- 3rd: zero sequence
    x[c + 4] = I1 * s2 * math.cos(a - ph)
  end
  return x
end
local N = 8000
local S = {}
for k = 0, N - 1 do S[k + 1] = sample(k) end
local function slice(a, b) local r = {} for k = a, b do r[#r + 1] = S[k] end return r end
local function phases(a, b, nch) -- nch x n matrix
  local m = {}
  for c = 1, nch do m[c] = {} for k = a, b do m[c][#m[c] + 1] = S[k][c] end end
  return m
end

-- pll ------------------------------------------------------------------------
local pl = sig.pll{fs = fs, f0 = 50}
assert(pl:theta() == nil and pl:freq() == nil and pl:amp() == nil and pl:amp_neg() == nil, "pll getters nil")
local pc = sig.pll{fs = fs}
local fr
for k = 1, N do fr = pl:push({S[k][1], S[k][2], S[k][3]}) end
local frc = pc:push(phases(1, N, 3))
near(frc, fr, 1e-9, "pll chunk freq")
near(pc:theta(), pl:theta(), 1e-9, "pll chunk theta")
near(pc:amp(), pl:amp(), 1e-9, "pll chunk amp")
assert(pl:theta() >= 0 and pl:theta() < 2 * pi, "theta range")
near(pl:freq(), f, 0.2, "pll freq")
near(pl:amp(), V1 * s2, 0.03 * V1 * s2, "pll amp")
local ps = sig.pll{fs = fs, layout = "samples"}
local s3c = {}
for k = 1, N do s3c[k] = {S[k][1], S[k][2], S[k][3]} end
near(ps:push(s3c), fr, 1e-9, "pll samples layout")
pl:reset()
assert(pl:theta() == nil and pl:freq() == nil, "pll reset")
fails(function() sig.pll{fs = 400} end, "fs|10")
fails(function() sig.pll{fs = fs, bw = 50} end, "bw")
fails(function() sig.pll{f0 = 50} end, "fs")

-- grid -----------------------------------------------------------------------
local function mk(o)
  o = o or {}
  o.fs, o.currents = fs, true
  return sig.grid(o)
end
local g1 = mk()
assert(g1:get() == nil and g1:harmonics() == nil and g1:inst() == nil, "nil before push")
local done1 = false
for k = 1, 150 do done1 = g1:push(S[k]) or done1 end -- < 1 cycle after the PLL start
assert(g1:get() == nil, "get nil before the first cycle")
local completed = false
for k = 151, N do completed = g1:push(S[k]) or completed end
assert(completed, "push returns true when a cycle completed")
local r1 = g1:get()
assert(r1.cycles >= 10, "cycles " .. r1.cycles)
near(r1.f, f, 0.01, "grid f")
assert(r1.rotation == "abc" and type(r1.locked) == "boolean")
assert(r1.v_thd, "v_thd after the harmonic window")

local g2 = mk()
local nxt = 1
while nxt <= N do -- chunks of 500 (6 x N), first sample time given as a number
  local last = math.min(nxt + 499, N)
  g2:push(phases(nxt, last, 6), (nxt - 1) / fs)
  nxt = last + 1
end
local g3 = mk{layout = "samples"}
nxt = 1
while nxt <= N do
  local last = math.min(nxt + 499, N)
  g3:push(slice(nxt, last))
  nxt = last + 1
end
local function same(a, b, msg)
  for _, key in ipairs{"f", "p_tot", "q_tot", "s_tot", "t", "cycles", "v_unb", "v_thd1"} do
    if type(a[key]) == "number" then near(a[key], b[key], 1e-9, msg .. " " .. key) end
  end
  for _, key in ipairs{"v_rms", "i_rms", "v_ll", "v_mag", "v_ang", "v_seq", "p", "q", "pf", "dpf", "v_thd", "i_thd"} do
    arr(a[key], b[key], 1e-9, msg .. " " .. key)
  end
end
same(r1, g2:get(), "phases chunks")
same(r1, g3:get(), "samples chunks")
for _, k in ipairs{"v_rms", "v_ll", "v_mag", "v_ang", "v_seq", "i_rms", "i_ang", "p", "q", "s", "pf", "dpf", "urms_half"} do
  assert(#r1[k] == 3, k)
end
near(r1.v_rms[1], math.sqrt(V1 ^ 2 + (0.04 * V1) ^ 2), 0.002 * V1, "v_rms")
near(r1.v_ll[1], s3 * V1, 0.002 * V1, "v_ll (3rd harmonic cancels line-to-line)")
near(r1.v_ang[2], -120, 0.1, "v_ang b")
near(r1.v_ang[3], 120, 0.1, "v_ang c")
near(r1.p_tot, 3 * V1 * I1 * math.cos(ph), 1e-3 * 3 * V1 * I1, "p_tot")
near(r1.q_tot, 3 * V1 * I1 * math.sin(ph), 1e-3 * 3 * V1 * I1, "q_tot")
near(r1.dpf[1], math.cos(ph), 1e-3, "dpf")
assert(r1.v_seq[3] < 0.01 * r1.v_seq[2], "negative sequence ~ 0")

-- harmonics
local h = g1:harmonics()
assert(#h.v == 3 and #h.v[1] == 40 and #h.v[3] == 40, "harmonics shape")
assert(h.i and #h.i == 3 and #h.i[1] == 40, "i harmonics with currents")
near(h.v[1][1], V1, 0.002 * V1, "fundamental")
near(h.v[1][3], 0.04 * V1, 0.002 * V1, "3rd harmonic")
near(h.v[2][3], 0.04 * V1, 0.002 * V1, "3rd harmonic b")
near(h.v[1][2], 0, 0.002 * V1, "no 2nd")
near(h.i[1][1], I1, 0.002 * I1, "i fundamental")
near(r1.v_thd[1], 4, 0.1, "v_thd")
local gv = sig.grid{fs = fs}
for k = 1, N do gv:push{S[k][1], S[k][2], S[k][3]} end
local hv = gv:harmonics()
assert(hv.i == nil and #hv.v == 3, "no i without currents")
assert(gv:get().p_tot == nil and gv:inst() == nil, "no power without currents")

-- v_thd absent until the first harmonic window
local gw = mk()
for k = 1, 1000 do gw:push(S[k]) end -- 5 cycles < 10-cycle window
local rw = gw:get()
assert(rw and rw.v_thd == nil and gw:harmonics() == nil, "no thd before the first window")

-- t as ISO string
local gi = mk{layout = "samples"}
gi:push(slice(1, 1000), "2024-01-01T00:00:00Z")
local ri = gi:get()
assert(ri and ri.t > 1.7e9, "ISO time: " .. tostring(ri and ri.t))

-- inst
local gn = mk{layout = "samples"}
gn:push(slice(1, 1000))
gn:push(slice(1001, 1400))
local ins = gn:inst()
assert(#ins.p == 400 and #ins.q == 400, "inst length")
for _, k in ipairs{1, 77, 400} do
  local x = S[1000 + k]
  local pp, qq = sig.pq({x[1], x[2], x[3]}, {x[4], x[5], x[6]})
  near(ins.p[k], pp, 1e-9, "inst p"); near(ins.q[k], qq, 1e-9, "inst q")
end
gn:push(S[1401])
assert(#gn:inst().p == 1, "inst of a single sample")

-- reset
g1:reset()
assert(g1:get() == nil and g1:harmonics() == nil and g1:inst() == nil, "grid reset")
for k = 1, N do g1:push(S[k]) end
same(g1:get(), g2:get(), "after reset")

-- events: sag on a, then clear
local ge = sig.grid{fs = fs, vnom = 230}
local function ev(t, c)
  local a = 2 * pi * 50 * t - c * D
  local m = (c == 0 and t >= 0.5 and t < 0.6) and 0.5 or 1
  return 230 * s2 * m * math.cos(a)
end
for k = 0, 9999 do
  local t = k / fs
  ge:push{ev(t, 0), ev(t, 1), ev(t, 2)}
end
local evs = ge:events()
assert(#evs == 1 and evs[1].type == "sag" and evs[1].phases == "a", "sag event")
near(evs[1].extreme, 0.5, 0.01, "sag extreme")
near(evs[1].duration, 0.1, 0.02, "sag duration")
assert(#ge:events() == 0, "events cleared")

-- errors ---------------------------------------------------------------------
local gerr = sig.grid{fs = fs}
fails(function() gerr:push{1, 2} end, "3 values or a 3 x n matrix (one row per phase) expected")
fails(function() gerr:push{{1, 2}, {3, 4}} end, "3 values or a 3 x n matrix (one row per phase) expected")
fails(function() mk():push{1, 2, 3} end, "6 values or a 6 x n matrix (one row per phase) expected")
fails(function() sig.grid{} end, "fs")
fails(function() sig.grid{fs = 900} end, "fs")
fails(function() sig.grid{fs = fs, sag = 1} end, "sag|interruption")
fails(function() sig.grid{fs = fs, harmonics = 64} end, "harmonics")
fails(function() sig.grid{fs = fs, interruption = 0.95} end, "interruption")
print("ok test_threephase.lua")
