-- slow ramp-and-return signal with noise: a plain threshold chatters
local fs = 100
local sch = sig.schmitt{lo = 0.4, hi = 0.6, fs = fs}
local prev, plain_edges = nil, 0
local T, X, S, P = {}, {}, {}, {} -- @hide
for n = 0, 8 * fs - 1 do
  local t = n / fs
  local x = 0.5 - 0.5 * math.cos(2 * math.pi * 0.25 * t) + 0.12 * (math.random() - 0.5)
  local state = sch:push(x)
  local above = x > 0.5 and 1 or 0
  if prev and above ~= prev then plain_edges = plain_edges + 1 end
  prev = above
  T[#T + 1], X[#X + 1], S[#S + 1], P[#P + 1] = t, x, 0.1 * state - 0.2, 0.1 * above - 0.35 -- @hide
end
save({t = T, x = X, schmitt = S, plain = P}, {"t", "x", "schmitt", "plain"}) -- @hide
print("plain threshold edges", plain_edges)
print("schmitt edges", sch:count())
print("last edge at", sch:t(), "freq", sch:freq())
