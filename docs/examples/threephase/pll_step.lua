-- DSOGI-PLL tracking a frequency step 50 -> 51 Hz at t = 0.5 s, with noise.
local fs = 5000
local pll = sig.pll{fs = fs, f0 = 50, bw = 20}
local C = {t = {}, f = {}}                      -- @hide
local th, A = 0, 325
for n = 0, 1.5 * fs - 1 do
  local t = n / fs
  th = th + 2 * math.pi * (t < 0.5 and 50 or 51) / fs
  local function v(k) return A * math.cos(th - k * 2 * math.pi / 3) + 2 * (math.random() - 0.5) end
  local f = pll:push({v(0), v(1), v(2)})
  C.t[#C.t + 1], C.f[#C.f + 1] = t, f           -- @hide
  if n == 0.4 * fs or n == 0.6 * fs or n == 1.4 * fs then print(string.format("t=%.2f", t), "freq", f) end
end
save(C, {"t", "f"})                             -- @hide
print("amp", pll:amp(), "amp_neg", pll:amp_neg(), "theta", pll:theta())
