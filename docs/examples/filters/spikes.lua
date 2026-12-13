-- A slow sine with occasional spikes: running median vs Hampel filter.
local med = sig.median{n = 7}
local hmp = sig.hampel{n = 7, k = 3}
local idx, raw, m, h = {}, {}, {}, {}
for i = 0, 199 do
  local x = math.sin(2 * math.pi * i / 100) + 0.02 * (math.random() - 0.5)
  if i % 37 == 20 then x = x + 5 end              -- a spike every 37 samples
  idx[i + 1], raw[i + 1] = i, x
  m[i + 1], h[i + 1] = med:push(x), hmp:push(x)
end
print("samples replaced by hampel", hmp:outliers())
print("at a spike: raw", raw[21], "median", m[21], "hampel", h[21])
print("clean sample 50 unchanged: hampel", h[50] == raw[50], "median", m[50] == raw[50])
save({i = idx, raw = raw, median = m, hampel = h}, {"i", "raw", "median", "hampel"})  -- @hide
