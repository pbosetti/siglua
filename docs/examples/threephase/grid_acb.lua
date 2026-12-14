-- Reverse rotation: phases b and c swapped. Detected after about one cycle.
local fs, w = 10000, 2 * math.pi * 50
local g = sig.grid{fs = fs}
for n = 0, 0.3 * fs - 1 do
  local t = n / fs
  g:push{325.27 * math.cos(w * t),
         325.27 * math.cos(w * t + 2 * math.pi / 3),   -- b leads a by 120 degrees: acb
         325.27 * math.cos(w * t - 2 * math.pi / 3)}
end
local r = g:get()
print("rotation", r.rotation, "f", r.f, "v_rms", r.v_rms)
print("v_ang", r.v_ang)                                -- angles keep the input labels
print("v_seq", r.v_seq, "v_unb", r.v_unb)              -- sequences of the actual rotation
