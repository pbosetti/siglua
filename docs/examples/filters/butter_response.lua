-- Gain of 5 Hz lowpass Butterworth filters of increasing order (fs = 100 Hz).
local fs, fc = 100, 5
for _, n in ipairs{1, 2, 4, 8} do
  local flt = sig.butter{type = "lp", order = n, fc = fc, fs = fs}
  local at_fc = flt:response(fc)           -- magnitude (phase is the 2nd result)
  local at_20 = flt:response(2 * fc)       -- one octave above the cutoff
  print("order", n, "sections", #flt:sos(), "gain at fc", at_fc, "at 2 fc", at_20)
end
-- Band filters have 2*order poles, i.e. `order` biquads.
local bp = sig.butter{type = "bp", order = 2, fc = {4, 8}, fs = fs}
print("bandpass order 2: sections", #bp:sos())

local cols, names = {f = {}}, {"f"}  -- @hide
for _, n in ipairs{1, 2, 4, 8} do  -- @hide
  local flt = sig.butter{order = n, type = "lp", fc = fc, fs = fs}  -- @hide
  local key = "order" .. n  -- @hide
  cols[key], names[#names + 1] = {}, key  -- @hide
  for i = 0, 200 do  -- @hide
    local f = 0.5 * 10 ^ (i / 200 * 1.6)  -- @hide
    if n == 1 then cols.f[i + 1] = f end  -- @hide
    cols[key][i + 1] = 20 * math.log(flt:response(f), 10)  -- @hide
  end  -- @hide
end  -- @hide
save(cols, names)  -- @hide
