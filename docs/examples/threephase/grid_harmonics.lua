-- Harmonic spectrum of phase a: 3rd (4 %), 5th (6 %), 7th (3 %), 11th (1.5 %).
local fs, w = 10000, 2 * math.pi * 50
local g = sig.grid{fs = fs, harmonics = 25}
local H = {[3] = 0.04, [5] = 0.06, [7] = 0.03, [11] = 0.015}
local C = {order = {}, rms = {}}                  -- @hide
for n = 0, 0.5 * fs - 1 do                         -- 25 cycles: two 200 ms windows
  local t, s = n / fs, {}
  for k = 0, 2 do
    local th = w * t - k * 2 * math.pi / 3
    local v = 325.27 * math.cos(th)
    for h, a in pairs(H) do v = v + a * 325.27 * math.cos(h * th) end
    s[k + 1] = v + 0.5 * (math.random() - 0.5)
  end
  g:push(s)
end
local h = g:harmonics().v[1]                        -- phase a: h[order]
print("V1", h[1])
for _, o in ipairs{3, 5, 7, 11} do print("h" .. o, h[o], "expected", H[o] * 325.27 / math.sqrt(2)) end
print("v_thd", g:get().v_thd[1], "expected", 100 * math.sqrt(0.04^2 + 0.06^2 + 0.03^2 + 0.015^2))
for o = 1, #h do C.order[o], C.rms[o] = o, h[o] end -- @hide
save(C, {"order", "rms"})                           -- @hide
