-- Two channels with three fractions: the result is one entry per fraction, each shaped like x
local q = sig.quantile{n = 5, p = {0, 0.5, 1}}
local r
for i = 1, 5 do r = q:push({i, 10 * i * i}) end
print("p=0   ", r[1][1], r[1][2])
print("p=0.5 ", r[2][1], r[2][2])
print("p=1   ", r[3][1], r[3][2])

-- A scalar p returns a result shaped like x; interpolation between order statistics
local s = sig.quantile{n = 4, p = 0.25}
local v
for _, x in ipairs{{1, 2}, {3, 4}, {5, 6}, {7, 8}} do v = s:push(x) end
print("p=0.25 ", v[1], v[2])
