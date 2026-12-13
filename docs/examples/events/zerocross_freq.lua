-- estimate the frequency of a noisy 5 Hz sine sampled at irregular 1 kHz-ish times
local zc = sig.zerocross{hyst = 0.2}
local t = 0
for _ = 1, 3000 do
  t = t + 0.001 * (0.8 + 0.4 * math.random())
  local x = math.sin(2 * math.pi * 5 * t) + 0.1 * (math.random() - 0.5)
  zc:push(x, t)
end
print("edges", zc:count())
print("freq", zc:freq())
print("last edge at", zc:t())
