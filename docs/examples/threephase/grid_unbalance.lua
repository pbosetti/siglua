-- Unbalanced supply: phase a at 230 V, b at 218 V, c at 242 V, phase of c shifted.
local fs, w = 10000, 2 * math.pi * 50
local g = sig.grid{fs = fs, vnom = 230}
local amp = {230, 218, 242}
local shift = {0, 0, math.rad(4)}
for n = 0, 0.3 * fs - 1 do
  local s = {}
  for k = 0, 2 do
    s[k + 1] = amp[k + 1] * math.sqrt(2) * math.cos(w * n / fs - k * 2 * math.pi / 3 + shift[k + 1])
      + 0.5 * (math.random() - 0.5)
  end
  g:push(s)
end
local r = g:get()
print("v_rms", r.v_rms)
print("v_seq {zero, pos, neg}", r.v_seq)
print("v_unb %", r.v_unb, "v_unb0 %", r.v_unb0)
print("v_ang", r.v_ang)
