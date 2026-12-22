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

local xs = {2, 4, 4, 4, 5, 5, 7, 9, 1, 3}
local n = #xs
local sum = 0
for _, x in ipairs(xs) do sum = sum + x end
local mean = sum / n
local m2, m3, m4, sq = 0, 0, 0, 0
for _, x in ipairs(xs) do
  local d = x - mean
  m2, m3, m4, sq = m2 + d * d, m3 + d ^ 3, m4 + d ^ 4, sq + x * x
end
local var = m2 / (n - 1)
local pm2, pm3, pm4 = m2 / n, m3 / n, m4 / n

local s = sig.stats()
for _, x in ipairs(xs) do s:push(x) end
near(s:count(), n); near(s:mean(), mean, 1e-12); near(s:var(), var, 1e-12)
near(s:std(), math.sqrt(var), 1e-12); near(s:min(), 1); near(s:max(), 9)
near(s:skew(), pm3 / pm2 ^ 1.5, 1e-9, "skew")
near(s:kurt(), pm4 / pm2 ^ 2 - 3, 1e-9, "kurt")
near(s:rms(), math.sqrt(sq / n), 1e-12)
local one = sig.stats(); one:push(3)
assert(one:var() ~= one:var(), "var of 1 sample is NaN")

-- element-wise on arrays: channel 2 is channel 1 * 10
local sa = sig.stats()
for _, x in ipairs(xs) do sa:push({x, x * 10}) end
local v = sa:var()
near(v[1], var, 1e-9); near(v[2], var * 100, 1e-7)
near(sa:max()[2], 90); near(sa:min()[1], 1)

-- ewma alpha
local e, m = sig.ewma{alpha = 0.3}, nil
for i, x in ipairs(xs) do
  m = (i == 1) and x or m + 0.3 * (x - m)
  near(e:push(x), m, 1e-12, "ewma " .. i)
end
near(e:mean(), m, 1e-12)
-- ewma tau mode with constant input stays constant
local et = sig.ewma{tau = 5, fs = 1}
for _ = 1, 10 do near(et:push(4), 4, 1e-12) end
local ea = sig.ewma{alpha = 0.5}
ea:push({0, 10}); arr(ea:push({2, 10}), {1, 10}, 1e-12)

-- mstats / movavg: window of 4
local N = 4
local ms, mv = sig.mstats{n = N}, sig.movavg{n = N}
for i, x in ipairs(xs) do
  local lo, w = math.max(1, i - N + 1), {}
  for j = lo, i do w[#w + 1] = xs[j] end
  local sm, mn, mx = 0, math.huge, -math.huge
  for _, y in ipairs(w) do sm = sm + y; mn = math.min(mn, y); mx = math.max(mx, y) end
  near(ms:push(x), sm / #w, 1e-12, "mstats " .. i)
  near(mv:push(x), sm / #w, 1e-12, "movavg " .. i)
  near(ms:count(), #w); near(ms:min(), mn); near(ms:max(), mx)
  table.sort(w)
  local med = (#w % 2 == 1) and w[(#w + 1) // 2] or (w[#w // 2] + w[#w // 2 + 1]) / 2
  near(ms:median(), med, 1e-12, "median " .. i)
end
local mm = sig.mstats{n = 2}
mm:push({1, 100}); arr(mm:push({3, 200}), {2, 150}, 1e-12)

-- stats{n}: the same window, O(1), no median unless p is non-empty
local sw, sq, ms2 = sig.stats{n = N}, sig.stats{n = N, p = {0.25, 0.75}}, sig.mstats{n = N}
local qq = sig.quantile{n = N, p = {0.25, 0.75}}
for i, x in ipairs(xs) do
  near(sw:push(x), ms2:push(x), 1e-12, "stats{n} mean " .. i)
  sq:push(x); qq:push(x)
  if i > 1 then near(sw:var(), ms2:var(), 1e-12) end; near(sw:min(), ms2:min()); near(sw:max(), ms2:max())
  arr(sq:quantile(), qq:get(), 1e-12, "stats{n, p} quantile " .. i)
  near(sq:median(), ms2:median(), 1e-12)
  near(ms2:quantile(), ms2:median(), 1e-12, "mstats default p = 0.5")
  if i >= N then
    local w, m, m2, m3 = {}, 0, 0, 0
    for j = i - N + 1, i do w[#w + 1] = xs[j]; m = m + xs[j] / N end
    for _, y in ipairs(w) do m2 = m2 + (y - m) ^ 2; m3 = m3 + (y - m) ^ 3 end
    if m2 > 0 then near(sw:skew(), math.sqrt(N) * m3 / m2 ^ 1.5, 1e-9, "window skew " .. i) end
  end
end
fails(function() sw:median() end, "option p")
fails(function() sig.stats{n = 4, p = {}}:quantile() end, "option p")
fails(function() sig.mstats{n = 4, p = {}}:median() end, "option p")
fails(function() sig.stats{p = 0.5} end, "needs n")
fails(function() sig.stats{n = 4, p = 2} end, "[0, 1]")
local sc = sig.stats{n = 2, p = 0.5}
sc:push({1, 100}); arr(sc:push({3, 200}), {2, 150}, 1e-12); arr(sc:quantile(), {2, 150}, 1e-12)

-- drift: p = 0.5 until enough samples; stationary noise-free ramp then step gives small p
local d = sig.drift{bufpow = 2}
for i = 1, 5 do near(d:push(1 + (i % 2) * 0.01), 0.5, 1e-12, "drift early") end
for i = 1, 60 do d:push(50 + (i % 2) * 0.01) end
assert(d:p() < 0.05, "drift detects a level shift")
near(d:drifted(), 1)
d:restart(); near(d:count(), 1)

-- cusum
local cu = sig.cusum{target = 0, k = 0, h = 5}
for _ = 1, 3 do assert(cu:push(0) == 0) end
assert(cu:push(10) == 1, "rise alarm")
local cd = sig.cusum{target = 0, k = 0, h = 5}
assert(cd:push(-10) == -1, "fall alarm")
near(cd:target(), 0)

-- cov
local cv = sig.cov()
local data = {{1, 2}, {2, 4}, {3, 6}, {4, 8.5}}
for _, p in ipairs(data) do cv:push(p) end
near(cv:count(), 4)
local mx, my = 2.5, 5.125
local sxx, sxy, syy = 0, 0, 0
for _, p in ipairs(data) do
  sxx = sxx + (p[1] - mx) ^ 2; sxy = sxy + (p[1] - mx) * (p[2] - my); syy = syy + (p[2] - my) ^ 2
end
arr(cv:mean(), {mx, my}, 1e-12)
local C = cv:cov()
near(C[1][1], sxx / 3, 1e-12); near(C[1][2], sxy / 3, 1e-12)
near(C[2][1], sxy / 3, 1e-12); near(C[2][2], syy / 3, 1e-12)
local R = cv:corr()
near(R[1][1], 1, 1e-12); near(R[1][2], sxy / math.sqrt(sxx * syy), 1e-12)

print("ok test_stats.lua")
