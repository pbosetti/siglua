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
-- peaks
local p = sig.peaks{delta = 1}
local found, vfound = false, false
for _, x in ipairs{0, 3, 0, 3, 0, 3, 0} do
  local r = p:push(x)
  if r == 1 then found = true elseif r == -1 then vfound = true end
end
assert(found and vfound, "peak and valley confirmed")
near(p:peak(), 3); near(p:valley(), 0)
local q = sig.peaks{delta = 1}
for _, x in ipairs{0, 0.2, 0, 0.3, 0} do assert(q:push(x) == 0, "below delta") end

-- schmitt
local sc = sig.schmitt{lo = -0.5, hi = 0.5}
near(sc:push(-1), 0); near(sc:push(0), 0); near(sc:push(1), 1)
near(sc:push(0), 1, 0, "hysteresis holds"); near(sc:push(-1), 0)
near(sc:edge(), -1); near(sc:state(), 0)
assert(sc:count() >= 2)
local sa = sig.schmitt{lo = -0.5, hi = 0.5}
local r = sa:push({-1, 1})
arr(r, {0, 1})

-- zerocross frequency on a sine
local fs, f0 = 1000, 50
local zc = sig.zerocross{fs = fs}
for i = 0, 999 do zc:push(math.sin(2 * math.pi * f0 * i / fs + 0.3)) end
near(zc:freq(), f0, 0.1, "zerocross freq")
local zh = sig.zerocross{level = 0, hyst = 0.1, fs = fs}
for i = 0, 999 do zh:push(math.sin(2 * math.pi * f0 * i / fs + 0.3) + 0.01 * math.sin(i * 17)) end
near(zh:freq(), f0, 0.5, "zerocross with hysteresis")
local za = sig.zerocross{fs = fs}
local fa
for i = 0, 499 do za:push({math.sin(2 * math.pi * 50 * i / fs + 0.3), math.sin(2 * math.pi * 100 * i / fs + 0.3)}) end
fa = za:freq()
near(fa[1], 50, 0.2); near(fa[2], 100, 0.5)

-- time
local t0 = sig.time("2024-06-01T00:00:00Z")
assert(type(t0) == "number")
near(sig.time("2024-06-01T00:00:01.5Z") - t0, 1.5, 1e-6)
near(sig.time("2024-06-01T02:00:00+02:00"), t0, 1e-6, "offset")
near(sig.time("2024-06-01T00:00:00"), t0, 1e-6, "no zone = UTC")
near(sig.time(12.5), 12.5)
assert(sig.time("hello") == nil)

-- rate
local rt = sig.rate{alpha = 0.5}
local v = rt:push(0)
assert(v ~= v, "NaN at first")
for i = 1, 20 do v = rt:push(i * 0.1) end
near(v, 10, 1e-6); near(rt:fs(), 10, 1e-6); near(rt:dt(), 0.1, 1e-9)
near(rt:jitter(), 0, 1e-9); near(rt:count(), 20, 0, "count = periods measured")

-- resample, scalar
local function mk(method)
  local r = sig.resample{fs = 10, method = method}
  r:push(0, 0.05)  -- first sample: result not checked
  return r
end
local lin = mk("linear")
assert(lin:push(1, 0.09) == nil, "nothing due")
local o = lin:push(2, 0.25)
assert(#o.t == 2 and #o.x == 2)
arr(o.t, {0.1, 0.2}, 1e-9)
near(o.x[1], 1 + (0.01 / 0.16), 1e-9); near(o.x[2], 1 + (0.11 / 0.16), 1e-9)
local hold = mk("hold")
hold:push(1, 0.09)
o = hold:push(2, 0.25)
arr(o.x, {1, 1}, 1e-9)
-- resample, array input: each x entry is an array
local ra = sig.resample{fs = 10}
ra:push({0, 10}, 0.05)
o = ra:push({2, 30}, 0.25)
assert(#o.t == 2 and type(o.x[1]) == "table" and #o.x[1] == 2)
arr(o.x[1], {0.5, 15}, 1e-9); arr(o.x[2], {1.5, 25}, 1e-9)
-- ISO times work too
local ri = sig.resample{fs = 1}
ri:push(1, "2024-06-01T00:00:00.5Z")
o = ri:push(2, "2024-06-01T00:00:02.5Z")
assert(o and #o.t >= 2)

-- vector helpers
near(sig.norm({3, 4}), 5, 1e-12)
near(sig.dot({1, 2, 3}, {4, 5, 6}), 32, 1e-12)
arr(sig.cross({1, 0, 0}, {0, 1, 0}), {0, 0, 1}, 1e-12)
arr(sig.cross({1, 2, 3}, {4, 5, 6}), {-3, 6, -3}, 1e-12)

print("ok test_events.lua")
