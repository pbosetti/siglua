-- sigma = 1; the mean rises by 1 sigma at sample 200: well inside the noise
local function gauss() return math.sqrt(-2 * math.log(1 - math.random())) * math.cos(2 * math.pi * math.random()) end
local c = sig.cusum{k = 0.5, h = 6, warmup = 100}   -- k = half the shift, h = 6 sigma
local n, x, pos, neg = {}, {}, {}, {} -- @hide
local alarms, over = {}, 0
for i = 1, 400 do
  local v = gauss() + (i > 200 and 1 or 0)
  if i > 200 and v > 3 then over = over + 1 end  -- a plain 3-sigma threshold
  if c:push(v) ~= 0 then alarms[#alarms + 1] = i end
  n[i], x[i], pos[i], neg[i] = i, v, c:pos(), -c:neg() -- @hide
end
print("learned target", c:target())
print("first alarm", alarms[1], "total", #alarms)  -- each alarm resets the sums, so a persistent shift re-alarms
print("threshold hits after the shift", over)
save({n = n, x = x, pos = pos, neg = neg}, {"n", "x", "pos", "neg"}) -- @hide
