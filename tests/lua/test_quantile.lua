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
  assert(type(a) == "table" and #a == #b, (msg or "arr") .. ": length")
  for i = 1, #a do near(a[i], b[i], tol, (msg or "arr") .. "[" .. i .. "]") end
end

-- brute-force reference (type 7)
local function ref(w, p)
  local s = {table.unpack(w)}
  table.sort(s)
  local pos = p * (#s - 1)
  local i = math.floor(pos)
  if i + 1 >= #s then return s[#s] end
  return s[i + 1] + (pos - i) * (s[i + 2] - s[i + 1])
end

-- median, growing then sliding (n = 4)
local q = sig.quantile{n = 4, p = 0.5}
local xs = {5, 1, 3, 9, 2, 8}
local med = {5, 3, 3, 4, 2.5, 5.5}
for i, x in ipairs(xs) do near(q:push(x), med[i], 1e-12, "median " .. i) end
near(q:get(), 5.5); near(q:count(), 4)

-- p = 0 / 1 give min / max
local lo, hi = sig.quantile{n = 3, p = 0}, sig.quantile{n = 3, p = 1}
local ys = {4, 7, 2, 9, 1, 6}
for i, y in ipairs(ys) do
  local w = {}
  for j = math.max(1, i - 2), i do w[#w + 1] = ys[j] end
  near(lo:push(y), math.min(table.unpack(w)), 1e-12, "min " .. i)
  near(hi:push(y), math.max(table.unpack(w)), 1e-12, "max " .. i)
end

-- array p on a ramp 0..10 (n large enough to hold it)
local r = sig.quantile{n = 20, p = {0, 0.25, 0.5, 1}}
local res
for i = 0, 10 do res = r:push(i) end
arr(res, {0, 2.5, 5, 10}, 1e-12, "ramp")
assert(type(res[1]) == "number")
arr(r:get(), {0, 2.5, 5, 10}, 1e-12, "ramp get")

-- random vs reference
math.randomseed(42)
for _, n in ipairs{1, 2, 5, 16} do
  local ps = {0, 0.1, 0.33, 0.5, 0.9, 1}
  local qs, qa = {}, sig.quantile{n = n, p = ps}
  for k, p in ipairs(ps) do qs[k] = sig.quantile{n = n, p = p} end
  local hist = {}
  for i = 1, 60 do
    local x = math.random() * 100 - 50
    hist[#hist + 1] = x
    local w = {}
    for j = math.max(1, #hist - n + 1), #hist do w[#w + 1] = hist[j] end
    local all = qa:push(x)
    for k, p in ipairs(ps) do
      near(qs[k]:push(x), ref(w, p), 1e-9, "n=" .. n .. " p=" .. p .. " i=" .. i)
      near(all[k], ref(w, p), 1e-9, "arr n=" .. n .. " p=" .. p)
    end
    near(qa:count(), #w)
  end
end

-- channels: array input
local ca = sig.quantile{n = 3, p = 0.5}
ca:push({1, 10}); ca:push({3, 30})
arr(ca:push({2, 20}), {2, 20}, 1e-12, "array ch")
local cb = sig.quantile{n = 3, p = {0, 1}}
cb:push({1, 10}); cb:push({3, 30})
local rb = cb:push({2, 20})
arr(rb[1], {1, 10}, 1e-12, "lo ch"); arr(rb[2], {3, 30}, 1e-12, "hi ch")

-- channels: matrix input
local cm = sig.quantile{n = 3, p = 0.5}
cm:push({{1, 2}, {3, 4}}); cm:push({{5, 6}, {7, 8}})
local m = cm:push({{3, 4}, {5, 6}})
arr(m[1], {3, 4}, 1e-12, "mat r1"); arr(m[2], {5, 6}, 1e-12, "mat r2")
local cn = sig.quantile{n = 3, p = {0, 1}}
cn:push({{1, 2}, {3, 4}}); cn:push({{5, 6}, {7, 8}})
local mn = cn:push({{3, 4}, {5, 6}})
arr(mn[1][1], {1, 2}, 1e-12); arr(mn[1][2], {3, 4}, 1e-12)
arr(mn[2][1], {5, 6}, 1e-12); arr(mn[2][2], {7, 8}, 1e-12)

-- get / count / reset / t ignored
local g = sig.quantile{n = 3, p = 0.5}
assert(g:get() == nil and g:count() == nil)
near(g:push(4, 123.0), 4); near(g:push(8, 0), 6)
near(g:get(), 6); near(g:count(), 2)
g:reset()
assert(g:get() == nil and g:count() == nil)
near(g:push(1), 1); near(g:count(), 1)

-- shape change restarts the windows
local sc = sig.quantile{n = 5, p = 0.5}
sc:push(1); sc:push(2); sc:push(3)
local v = sc:push({7, 9})
arr(v, {7, 9}, 1e-12, "restart"); near(sc:count(), 1)

-- NaN
fails(function() sig.quantile{n = 3, p = 0.5}:push(0 / 0) end, "nan")

-- errors
fails(function() sig.quantile{n = 3} end, "option 'p' is required")
fails(function() sig.quantile{p = 0.5} end, "option 'n' is required")
fails(function() sig.quantile{n = 3, p = 1.5} end, "fractions must be numbers in [0, 1]")
fails(function() sig.quantile{n = 3, p = -0.1} end, "fractions must be numbers in [0, 1]")
fails(function() sig.quantile{n = 3, p = {0.5, 2}} end, "fractions must be numbers in [0, 1]")
fails(function() sig.quantile{n = 3, p = {0.5, "a"}} end, "fractions must be numbers in [0, 1]")
fails(function() sig.quantile{n = 3, p = {}} end, "must not be empty")
fails(function() sig.quantile{n = 3, p = true} end, "must be a number or an array of numbers")
fails(function() sig.quantile{n = 3, p = "x"} end, "must be a number or an array of numbers")
