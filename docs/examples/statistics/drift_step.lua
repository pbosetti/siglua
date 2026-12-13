-- Noise around 0, a small step of +1.5 (sigma = 1) at sample 400
local function gauss() return math.sqrt(-2 * math.log(1 - math.random())) * math.cos(2 * math.pi * math.random()) end
local d = sig.drift{bufpow = 4, alpha = 0.01}   -- buffer of 16 samples
local n, x, p = {}, {}, {} -- @hide
local first
for i = 1, 600 do
  local v = gauss() + (i > 400 and 1.5 or 0)
  d:push(v)
  if d:drifted() == 1 and not first then first = i end
  n[i], x[i], p[i] = i, v, d:p() -- @hide
end
print("first alarm at sample", first)
print("p, count, drifted", d:p(), d:count(), d:drifted())

d:restart()                     -- forget the old mean: the next buffer is the reference
print("count after restart", d:count())
save({n = n, x = x, p = p}, {"n", "x", "p"}) -- @hide
