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

local function naive_acf(x, maxlag)
  local n, m = #x, 0
  for _, v in ipairs(x) do m = m + v end
  m = m / n
  local c = {}
  for k = 0, maxlag do
    local s = 0
    for t = 1, n - k do s = s + (x[t] - m) * (x[t + k] - m) end
    c[k + 1] = s
  end
  local r = {}
  for k = 1, maxlag + 1 do r[k] = c[k] / c[1] end
  return r
end
-- Durbin-Levinson
local function naive_pacf(r)
  local phi, out = {}, {1}
  for k = 1, #r - 1 do
    local num, den = r[k + 1], 1
    for j = 1, k - 1 do num = num - phi[j] * r[k - j + 1]; den = den - phi[j] * r[j + 1] end
    local a = num / den
    local new = {}
    for j = 1, k - 1 do new[j] = phi[j] - a * phi[k - j] end
    new[k] = a
    phi, out[k + 1] = new, a
  end
  return out
end

local x = {1, 3, 2, 5, 4, 6, 3, 8, 5, 4, 7, 2}
local n = #x

-- acf / pacf vs naive
local a = sig.acf(x, 5)
assert(#a.lag == 6 and #a.r == 6)
for k = 0, 5 do near(a.lag[k + 1], k) end
local want = naive_acf(x, 5)
arr(a.r, want, 1e-12, "acf")
near(a.r[1], 1, 1e-12)
local p = sig.pacf(x, 5)
arr(p.r, naive_pacf(want), 1e-12, "pacf")
near(p.r[1], 1, 1e-12)

-- fs scaling
local af = sig.acf(x, 4, 10)
for k = 0, 4 do near(af.lag[k + 1], k / 10) end
arr(af.r, naive_acf(x, 4), 1e-12, "acf fs")
near(sig.pacf(x, 3, 4).lag[4], 0.75)

-- default maxlag and clamping
assert(#sig.acf(x).r == n // 2 + 1, "default maxlag n//2")
assert(#sig.acf(x, 100).r == n, "clamped to n-1")
assert(#sig.pacf(x).r == n // 2 + 1)

-- nil cases and errors
assert(sig.acf({5, 5, 5, 5}) == nil, "constant")
assert(sig.pacf({5, 5, 5, 5}) == nil, "constant pacf")
assert(sig.acf({1}) == nil, "one sample")
assert(sig.pacf({1}) == nil, "one sample pacf")
fails(function() sig.acf(x, -1) end, "maxlag|negative|lag")
fails(function() sig.pacf(x, -1) end, "maxlag|negative|lag")

-- streaming, number input
local N, HOP = 8, 3
local s = {}
for i = 1, 30 do s[i] = math.sin(0.7 * i) + 0.1 * (i % 5) end
local ac = sig.autocorr{n = N, maxlag = 3, hop = HOP, fs = 2}
local nresults, last = 0, nil
for i = 1, #s do
  local r = ac:push(s[i])
  local expect = i >= N and (i - N) % HOP == 0
  assert((r ~= nil) == expect, "result timing at sample " .. i)
  if r then
    nresults = nresults + 1
    last = r
    local w = {}
    for j = i - N + 1, i do w[#w + 1] = s[j] end
    local wr = naive_acf(w, 3)
    arr(r.acf, wr, 1e-12, "stream acf")
    arr(r.pacf, naive_pacf(wr), 1e-12, "stream pacf")
    for k = 0, 3 do near(r.lag[k + 1], k / 2) end
    near(r.ci, 1.96 / math.sqrt(N), 1e-12)
  end
end
assert(nresults == (#s - N) // HOP + 1)
arr(ac:get().acf, last.acf, 0, "get")
ac:reset()
for i = 1, N - 1 do assert(ac:push(s[i]) == nil, "nil after reset") end
assert(ac:push(s[N]) ~= nil, "first frame after reset")

-- default hop = n
local ad = sig.autocorr{n = 4}
for i = 1, 3 do assert(ad:push(i * i) == nil) end
assert(ad:push(16) ~= nil)
for i = 1, 3 do assert(ad:push(i) == nil) end
assert(ad:push(9) ~= nil)

-- array input: one acf per channel, channels independent
local am = sig.autocorr{n = N, maxlag = 3, hop = N}
local res
for i = 1, N do res = am:push({s[i], 2 * s[i] + 1}) end
assert(res and type(res.acf[1]) == "table" and #res.acf == 2 and #res.pacf == 2)
arr(res.acf[1], res.acf[2], 1e-12, "affine invariance acf")
arr(res.pacf[1], res.pacf[2], 1e-12, "affine invariance pacf")
local single = sig.autocorr{n = N, maxlag = 3, hop = N}
local r1
for i = 1, N do r1 = single:push(s[i]) end
arr(res.acf[1], r1.acf, 1e-12, "channel vs scalar")

-- option errors
fails(function() sig.autocorr{n = 8, maxlag = 8} end, "maxlag")
fails(function() sig.autocorr{maxlag = 2} end, "n")
print("ok test_acf.lua")
