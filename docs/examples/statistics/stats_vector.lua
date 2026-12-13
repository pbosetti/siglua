-- A 3-vector: each component is an independent channel
local s = sig.stats()
for i = 1, 1000 do
  s:push({math.sin(i * 0.1), 5 + math.random(), 100 * math.random()})
end
print("mean", s:mean())
print("std ", s:std())
print("rms ", s:rms())
print("min ", s:min())
