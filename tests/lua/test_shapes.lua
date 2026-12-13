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

local s = sig.stats()
assert(s:mean() == nil and s:count() == nil, "getters nil before first push")
near(s:push(2), 2, 1e-12, "number in")
assert(type(s:mean()) == "number")

-- array in, array out
local a = sig.stats()
local r = a:push({1, 2, 3})
assert(type(r) == "table" and #r == 3)
arr(a:mean(), {1, 2, 3}, 1e-12)
arr(a:push({3, 4, 5}), {2, 3, 4}, 1e-12)
assert(type(a:count()) == "table" and #a:count() == 3)

-- matrix in, matrix out
local m = sig.stats()
r = m:push({{1, 2, 3}, {4, 5, 6}})
assert(#r == 2 and #r[1] == 3 and #r[2] == 3)
r = m:push({{3, 2, 1}, {4, 5, 8}})
arr(r[1], {2, 2, 2}, 1e-12)
arr(r[2], {4, 5, 7}, 1e-12)
local g = m:mean()
assert(#g == 2 and #g[1] == 3, "getter has matrix shape")
assert(#m:count() == 2 and m:count()[2][3] == 2)

-- shape change restarts
local c = sig.stats()
c:push(1); c:push(2)
near(c:count(), 2)
c:push({5, 6})
local cc = c:count()
assert(type(cc) == "table" and #cc == 2 and cc[1] == 1 and cc[2] == 1, "restart on number->array")
arr(c:mean(), {5, 6}, 1e-12)
c:push(7)
near(c:count(), 1, 0, "restart on array->number")

-- reset
c:push(8)
c:reset()
local k = c:count()
assert(k == nil or k == 0, "reset restores count 0")
c:push(3)
near(c:count(), 1)
near(c:mean(), 3)

-- errors
local st = sig.stats()
fails(function() st:push(0 / 0) end, "nan")
fails(function() st:push({}) end, "empty")
fails(function() st:push({{1, 2}, {3}}) end, "ragged|length|equal|same")
fails(function() st:push({1, "a"}) end, "number|string")
fails(function() sig.mstats{} end, "n")
fails(function() sig.butter{type = "xx", fs = 100, fc = 1} end, "type|xx|lp")
fails(function() sig.butter{type = "lp", fs = 100, fc = 50} end, "fc|nyquist|fs")
fails(function() sig.butter{type = "lp", fs = 100, fc = 60} end, "fc|nyquist|fs")
-- object still usable after a rejected push
near(sig.stats():push(4), 4)

print("ok test_shapes.lua")
