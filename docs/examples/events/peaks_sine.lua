local fs = 50
local p = sig.peaks{delta = 0.5, fs = fs}
local T, X, PT, PV, VT, VV = {}, {}, {}, {}, {}, {} -- @hide
for n = 0, 4 * fs - 1 do
  local t = n / fs
  local x = math.sin(2 * math.pi * 0.8 * t) + 0.1 * (math.random() - 0.5)
  T[#T + 1], X[#X + 1] = t, x -- @hide
  local e = p:push(x)
  if e == 1 then
    -- the peak is reported late (when x fell 0.5 below it) but with its own time
    print("peak", p:peak_t(), p:peak(), "confirmed at", t)
    PT[#PT + 1], PV[#PV + 1] = p:peak_t(), p:peak() -- @hide
  elseif e == -1 then
    print("valley", p:valley_t(), p:valley(), "confirmed at", t)
    VT[#VT + 1], VV[#VV + 1] = p:valley_t(), p:valley() -- @hide
  end
end
save({t = T, x = X}, {"t", "x"}, "signal") -- @hide
save({t = PT, x = PV}, {"t", "x"}, "peaks") -- @hide
save({t = VT, x = VV}, {"t", "x"}, "valleys") -- @hide
