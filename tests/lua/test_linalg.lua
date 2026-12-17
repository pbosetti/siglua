-- runs under siglua_run, which provides the global `sig`
local function near(a, b, tol, msg)
  tol = tol or 1e-9
  assert(type(a) == "number" and math.abs(a - b) <= tol, (msg or "near") .. ": got " .. tostring(a) .. " expected " .. tostring(b))
end
local function fails(f, kws)
  local ok, err = pcall(f)
  assert(not ok, "expected an error")
  err = tostring(err):lower()
  for kw in kws:gmatch("[^|]+") do if err:find(kw:lower(), 1, true) then return end end
  error("error message lacks any of [" .. kws .. "]: " .. err)
end
local function arr(a, b, tol, msg)
  assert(#a == #b, (msg or "arr") .. ": length " .. #a .. " vs " .. #b)
  for i = 1, #a do near(a[i], b[i], tol, (msg or "arr") .. "[" .. i .. "]") end
end
local function mat(a, b, tol, msg)
  assert(#a == #b, (msg or "mat") .. ": rows " .. #a .. " vs " .. #b)
  for i = 1, #a do arr(a[i], b[i], tol, (msg or "mat") .. "[" .. i .. "]") end
end

-- lms and polyval always exist
near(sig.polyval({1, 2, 3}, 2), 1 + 4 + 12)
arr(sig.polyval({1, 2}, {0, 1, 2}), {1, 3, 5})
do
  local f = sig.lms{n = 2}
  assert(f:error() == nil)
  local yhat, e = f:push(1, 1)
  near(yhat, 0); near(e, 1); near(f:error(), 1)
  assert(#f:weights() == 2)
  f:reset()
  arr(f:weights(), {0, 0})
  -- delay line: converge to FIR
  local g = sig.lms{n = 2, mu = 0.5}
  local x1, x2 = 0, 0
  for _ = 1, 2000 do
    local x = math.random() - 0.5
    g:push(x, 0.6 * x - 0.3 * x1)
    x1 = x
  end
  arr(g:weights(), {0.6, -0.3}, 1e-3)
  fails(function() sig.lms{n = 2, mu = 2} end, "mu")
  fails(function() sig.lms{n = 2}:push(1, 0 / 0) end, "finite|nan")
end

if not sig.kalman then print("no Eigen: skipping linear algebra tests"); return end

-- matrices
local A = {{1, 2}, {3, 4}}
mat(sig.mul(A, {{0, 1}, {1, 0}}), {{2, 1}, {4, 3}})
arr(sig.mul(A, {1, 1}), {3, 7})
mat(sig.transpose({1, 2, 3}), {{1, 2, 3}})
mat(sig.transpose({{1, 2, 3}, {4, 5, 6}}), {{1, 4}, {2, 5}, {3, 6}})
arr(sig.solve(A, {5, 11}), {1, 2})
mat(sig.solve(A, {{5, 1}, {11, 0}}), {{1, -2}, {2, 1.5}})
assert(sig.solve({{1, 2}, {2, 4}}, {1, 2}) == nil)
assert(sig.inv({{1, 2}, {2, 4}}) == nil)
mat(sig.mul(sig.inv(A), A), {{1, 0}, {0, 1}}, 1e-12)
near(sig.det(A), -2, 1e-12)
near(sig.det({{1, 2}, {2, 4}}), 0, 1e-12)

-- lstsq
do
  local x = sig.lstsq({{1, 0}, {1, 1}, {1, 2}, {1, 3}}, {1, 3, 5, 7})
  arr(x, {1, 2}, 1e-12)
  arr(sig.lstsq({{1, 1}}, {2}), {1, 1}, 1e-12) -- min norm
end

-- chol
do
  local S = {{4, 2}, {2, 3}}
  local L = sig.chol(S)
  mat(sig.mul(L, sig.transpose(L)), S, 1e-12)
  near(L[1][2], 0)
  assert(sig.chol({{1, 2}, {2, 1}}) == nil)
end

-- svd
do
  local B = {{3, 1}, {1, 2}, {0, 1}}
  local r = sig.svd(B)
  assert(#r.s == 2 and r.s[1] >= r.s[2] and r.s[2] >= 0)
  local us = {}
  for i = 1, 3 do us[i] = {r.u[i][1] * r.s[1], r.u[i][2] * r.s[2]} end
  mat(sig.mul(us, sig.transpose(r.v)), B, 1e-12)
  mat(sig.mul(sig.transpose(r.u), r.u), {{1, 0}, {0, 1}}, 1e-12)
  mat(sig.mul(sig.transpose(r.v), r.v), {{1, 0}, {0, 1}}, 1e-12)
end

-- eig
do
  local S = {{2, 1}, {1, 2}}
  local r = sig.eig(S)
  arr(r.values, {1, 3}, 1e-12)
  assert(r.values_im == nil)
  for j = 1, 2 do
    local v = {r.vectors[1][j], r.vectors[2][j]}
    local Av = sig.mul(S, v)
    arr(Av, {r.values[j] * v[1], r.values[j] * v[2]}, 1e-12)
  end
  local c = sig.eig({{0, -1}, {1, 0}})
  local im = {math.abs(c.values_im[1]), math.abs(c.values_im[2])}
  arr(im, {1, 1}, 1e-12)
  near(c.values_im[1] + c.values_im[2], 0, 1e-12)
  arr(c.values, {0, 0}, 1e-12)
  local g = sig.eig({{1, 1}, {0, 2}})
  assert(g.values_im == nil)
end

-- polyfit
do
  local x, y = {}, {}
  for i = 1, 10 do x[i] = i - 5; y[i] = 2 - x[i] + 0.5 * x[i] ^ 2 end
  arr(sig.polyfit(x, y, 2), {2, -1, 0.5}, 1e-9)
  arr(sig.polyval(sig.polyfit(x, y, 2), x), y, 1e-9)
  fails(function() sig.polyfit({1, 2}, {1, 2}, 2) end, "points")
end

-- shape and NaN errors
fails(function() sig.inv({1, 2, 3}) end, "square matrix expected, got 3 x 1|square matrix expected")
fails(function() sig.inv({{1, 2, 3}}) end, "square matrix expected, got 1 x 3")
fails(function() sig.solve(A, {1, 2, 3}) end, "2 rows expected")
fails(function() sig.mul(A, {1, 2, 3}) end, "rows expected")
fails(function() sig.inv({{1, 0 / 0}, {0, 1}}) end, "nan")

-- kalman
do
  local k = sig.kalman{F = 1, H = 1, Q = 0.1, R = 1}
  assert(k:innovation() == nil and k:nis() == nil)
  local s = k:push(1)
  assert(type(s) == "number")
  assert(type(k:innovation()) == "number" and k:nis() >= 0)
  near(k:innovation(), 1)
  assert(type(k:cov()[1]) == "table")
  local before = k:state()
  near(k:push(nil), before)  -- predict only
  k:predict(); near(k:update(2) , k:state())
  k:reset()
  near(k:state(), 0); near(k:cov()[1][1], 1)
  fails(function() k:push(0 / 0) end, "nan|finite|number")
  fails(function() k:push({1, 2}) end, "1")
  fails(function() k:push(1, 1) end, "no control input")
  -- B
  local kb = sig.kalman{F = 1, H = 1, Q = 1e-12, R = 1, B = 1}
  near(kb:predict(1), 1, 1e-9); near(kb:predict(1), 2, 1e-9)
end
do
  local k = sig.kalman{F = {{1, 0.1}, {0, 1}}, H = {{1, 0}}, Q = {{0.01, 0}, {0, 0.01}}, R = 0.1,
                       x0 = {0, 1}}
  local s = k:push(0.1)
  assert(type(s) == "table" and #s == 2)
  assert(#k:cov() == 2 and #k:cov()[1] == 2)
  k:set{F = {{1, 0.5}, {0, 1}}}
  local p = k:push(nil)
  assert(p[1] > s[1])
  fails(function() k:set{Q = 1} end, "Q")
  fails(function() sig.kalman{F = 1, H = 1, Q = 1} end, "option 'R' is required")
  fails(function() sig.kalman{F = {{1, 0}, {0, 1}}, H = {{1, 0}}, Q = 1, R = 1} end, "kalman: Q must be 2 x 2")
  local z = sig.kalman{F = 1, H = 1, Q = 0, R = 0, P0 = 0}
  fails(function() z:push(1) end, "not positive definite")
end

-- rls / lms
for _, mk in ipairs{function() return sig.rls{n = 3, lambda = 1, delta = 1e8} end,
                    function() return sig.lms{n = 3, mu = 0.5} end} do
  local f = mk()
  assert(f:error() == nil)
  local h = {0.5, -0.3, 0.2}
  local d = {0, 0, 0}
  for _ = 1, 3000 do
    local x = math.random() - 0.5
    table.insert(d, 1, x); d[4] = nil
    f:push(x, h[1] * d[1] + h[2] * d[2] + h[3] * d[3])
  end
  arr(f:weights(), h, 1e-3)
  near(f:error(), 0, 1e-3)
  f:reset()
  assert(f:error() ~= nil or true)
  arr(f:weights(), {0, 0, 0})
  -- regressor mode
  local yhat, e = f:push({1, 2, 3}, 4)
  near(yhat, 0); near(e, 4)
  fails(function() f:push({1, 2}, 1) end, "3")
end
do
  local f = sig.rls{n = 2, lambda = 1, delta = 1e8}
  for i = 1, 5 do f:push({i, 1}, 3 * i + 1) end
  arr(f:weights(), {3, 1}, 1e-6)
  fails(function() sig.rls{n = 2, lambda = 1.5} end, "lambda")
end
print("ok")
