local function near(a, b, tol, msg)
  tol = tol or 1e-9
  assert(type(a) == "number" and math.abs(a - b) <= tol, (msg or "near") .. ": got " .. tostring(a) .. " expected " .. tostring(b))
end
-- fails(f, "kw1|kw2"): f must raise and the lowercased message must contain one keyword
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

-- lowpass / highpass
local lp = sig.lowpass{fc = 1, fs = 100}
for _ = 1, 5 do near(lp:push(5), 5, 1e-12, "lowpass constant") end
local la = sig.lowpass{tau = 2}
arr(la:push({3, -3}), {3, -3}, 1e-12, "lowpass array first sample")
local hp = sig.highpass{fc = 1, fs = 100}
near(hp:push(5), 0, 1e-12, "highpass first")
near(hp:push(5), 0, 1e-9, "highpass constant")
assert(hp:push(6) > 0)

-- butter
local b = sig.butter{type = "lp", order = 4, fc = 10, fs = 100}
local sos = b:sos()
assert(#sos == 2, "order 4 -> 2 sections")
for _, sec in ipairs(sos) do assert(#sec == 6); near(sec[4], 1, 1e-12) end
local mag, ph = b:response(10)
near(mag, 1 / math.sqrt(2), 1e-6, "-3 dB at fc"); assert(type(ph) == "number")
near((b:response(0.01)), 1, 1e-3); assert(b:response(40) < 0.01)
for _ = 1, 5 do near(b:push(3), 3, 1e-9, "butter no DC transient") end
local bm = sig.butter{type = "lp", order = 2, fc = 5, fs = 100}
local r = bm:push({{1, 2, 3}, {4, 5, 6}})
assert(#r == 2 and #r[1] == 3)
r = bm:push({{1, 2, 3}, {4, 5, 6}})
arr(r[2], {4, 5, 6}, 1e-9)
local bp = sig.butter{type = "bp", order = 2, fc = {8, 12}, fs = 100}
assert(bp:response(10) > 0.9 and bp:response(1) < 0.2)
-- an odd order has a first-order section: still 6 numbers each
for _, sec in ipairs(sig.butter{type = "hp", order = 3, fc = 10, fs = 100}:sos()) do assert(#sec == 6) end

-- notch
local nt = sig.notch{f0 = 10, q = 30, fs = 100}
assert(nt:response(10) < 1e-3, "notch zero at f0")
near((nt:response(1)), 1, 0.01)
near(nt:push(2), 2, 1e-9)

-- custom sos equals butter
local b2 = sig.butter{type = "lp", order = 4, fc = 10, fs = 100}
local cs = sig.sos(b2:sos())
local ref = sig.butter{type = "lp", order = 4, fc = 10, fs = 100}
for i = 1, 50 do
  local x = math.sin(i * 0.7) + (i % 3)
  near(cs:push(x), ref:push(x), 1e-9, "sos vs butter " .. i)
end

-- fir
local f = sig.fir{taps = {0.5, 0.5}}
arr(f:taps(), {0.5, 0.5}, 1e-12)
near(f:push(2), 2, 1e-12, "first sample fills history")
near(f:push(4), 3, 1e-12)
near(f:push(8), 6, 1e-12)
local d = sig.fir_design{type = "lp", n = 11, fc = 10, fs = 100}
assert(#d == 11)
local sum = 0
for i = 1, #d do sum = sum + d[i]; near(d[i], d[#d + 1 - i], 1e-12, "symmetric") end
near(sum, 1, 1e-6, "unit DC gain")
arr(sig.fir{type = "lp", n = 11, fc = 10, fs = 100, window = "hamming"}:taps(), d, 1e-12)
local k0 = sig.fir_design{type = "lp", n = 11, fc = 10, fs = 100, window = "kaiser", beta = 0}
arr(k0, sig.fir_design{type = "lp", n = 11, fc = 10, fs = 100, window = "rect"}, 1e-12, "kaiser beta 0 is rect")
local hd = sig.fir_design{type = "hp", n = 11, fc = 10, fs = 100}
local hs = 0
for i = 1, #hd do hs = hs + hd[i] end
near(hs, 0, 1e-6, "highpass zero DC")
local okhp = pcall(sig.fir_design, {type = "hp", n = 10, fc = 10, fs = 100})
assert(okhp == false, "hp needs odd n")

-- median / hampel
local md = sig.median{n = 3}
for _, x in ipairs{1, 9, 2} do md:push(x) end
near(md:push(8), 8); near(md:push(1), 2)
local h = sig.hampel{n = 7, k = 3}
for _ = 1, 10 do near(h:push(1), 1, 1e-12) end
near(h:push(100), 1, 1e-9, "outlier replaced")
near(h:outliers(), 1)

-- savgol on a ramp: center -> delay 2, derivative -> slope
local sg = sig.savgol{n = 5, order = 2}
assert(#sg:taps() == 5)
local sd = sig.savgol{n = 5, order = 2, deriv = 1, fs = 1}
local o, od
for i = 1, 12 do o = sg:push(i); od = sd:push(i) end
near(o, 10, 1e-9, "savgol delay (n-1)/2"); near(od, 1, 1e-9, "savgol derivative")
local se = sig.savgol{n = 5, order = 2, at = "end"}
local oe
for i = 1, 12 do oe = se:push(i) end
near(oe, 12, 1e-9, "savgol at end")

-- deriv with explicit times
local dv = sig.deriv{}
near(dv:push(0, 0), 0); near(dv:push(10, 2), 5)
local di = sig.deriv{}
near(di:push(0, "2024-06-01T00:00:00Z"), 0)
near(di:push(3, "2024-06-01T00:00:01Z"), 3, 1e-9, "ISO times")
local dn = sig.deriv{fs = 10}
dn:push(0); near(dn:push(1), 10, 1e-9, "dt = 1/fs")

-- integ (trapezoid)
local ig = sig.integ{}
near(ig:push(2, 0), 0); near(ig:push(2, 1), 2); near(ig:push(4, 3), 8)
local ii = sig.integ{fs = 1}
near(ii:push(1, "2024-06-01T00:00:00Z"), 0); near(ii:push(1, "2024-06-01T00:00:02Z"), 2, 1e-9)
local iu = sig.integ{}
iu:push(1); iu:push(1); near(iu:push(1), 2, 1e-12)

print("ok test_filters.lua")
