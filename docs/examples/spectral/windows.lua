local n = 32
for _, k in ipairs({"rect", "hann", "hamming", "blackman", "flattop", "kaiser"}) do
  local w = sig.window(k, n)
  local sum = 0
  for i = 1, n do sum = sum + w[i] end
  print(k, "coherent gain", sum / n)    -- amplitude correction used by sig.amp
end
-- periodic (default) vs symmetric: the symmetric one reaches 1 at the centre pair
local p, s = sig.window("hann", 8), sig.window("hann", 8, true)
print("periodic", p)
print("symmetric", s)
local cols, order = {i = {}}, {"i"} -- @hide
for _, k in ipairs({"rect", "hann", "hamming", "blackman", "flattop", "kaiser"}) do -- @hide
  local w = sig.window(k, 64); cols[k] = w; order[#order + 1] = k -- @hide
end -- @hide
for i = 1, 64 do cols.i[i] = i - 1 end -- @hide
save(cols, order) -- @hide
