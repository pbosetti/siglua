-- irregular samples of a 1 Hz sine, resampled to 20 Hz
local rs = sig.resample{fs = 20, method = "linear"}
local RT, RX, IT, IX = {}, {}, {}, {} -- @hide
local t, nraw, nres = 0, 0, 0
while t < 2 do
  local x = math.sin(2 * math.pi * t)
  IT[#IT + 1], IX[#IX + 1] = t, x -- @hide
  nraw = nraw + 1
  local out = rs:push(x, t)  -- nil, or {t = {...}, x = {...}}
  if out then
    nres = nres + #out.t
    for i = 1, #out.t do RT[#RT + 1], RX[#RX + 1] = out.t[i], out.x[i] end -- @hide
  end
  t = t + 0.03 + 0.1 * math.random()
end
print("raw samples", nraw, "resampled", nres)
print(rs:push(0, 0.5))  -- older than the last sample: dropped, returns nil
local r2 = sig.resample{fs = 1, method = "hold"}
print(r2:push({1, 10}, 0))
print(r2:push({2, 20}, 2.5))
save({t = IT, x = IX}, {"t", "x"}, "raw") -- @hide
save({t = RT, x = RX}, {"t", "x"}, "grid") -- @hide
