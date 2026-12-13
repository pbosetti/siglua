-- nominal 100 Hz stream with +-2 ms of timestamp jitter
local r = sig.rate{alpha = 0.02}
for n = 0, 999 do
  r:push(n * 0.01 + 0.004 * (math.random() - 0.5))
end
print("fs", r:fs(), "dt", r:dt())
print("jitter", r:jitter(), "periods", r:count())
r:push(5)  -- time going backwards is ignored
print("periods", r:count())
