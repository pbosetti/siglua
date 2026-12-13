-- Cumulative statistics of 1..10 plus one outlier
local s = sig.stats()
for i = 1, 10 do s:push(i) end
print("n, mean, var", s:count(), s:mean(), s:var())
print("skew, kurt", s:skew(), s:kurt())  -- symmetric, flat (uniform-like) data
s:push(40)
print("min, max", s:min(), s:max())
print("mean, std", s:mean(), s:std())
print("skew", s:skew())                  -- the outlier makes it strongly positive
print("rms", s:rms())
