-- Power-quality analyser on V and I at 10 kHz: 230 V RMS, 5th harmonic (3 %),
-- current 10 A RMS lagging 30 degrees, with 5 % of 5th harmonic current.
local fs, w = 10000, 2 * math.pi * 50
local g = sig.grid{fs = fs, currents = true}
local function ph(k) return -k * 2 * math.pi / 3 end
local function noise() return 1 * (math.random() - 0.5) end
for n = 0, 0.5 * fs - 1 do
  local t = n / fs
  local s = {}
  for k = 0, 2 do
    s[k + 1] = 325.27 * math.cos(w * t + ph(k)) + 0.03 * 325.27 * math.cos(5 * (w * t + ph(k))) + noise()
    s[k + 4] = 14.142 * math.cos(w * t + ph(k) - math.rad(30)) + 0.05 * 14.142 * math.cos(5 * (w * t + ph(k))) + 0.05 * noise()
  end
  g:push(s)
end
local r = g:get()
print("f", r.f, "locked", r.locked, "rotation", r.rotation, "cycles", r.cycles)
print("v_rms", r.v_rms, "v_ll", r.v_ll)
print("v_ang", r.v_ang, "v_thd", r.v_thd)
print("i_rms", r.i_rms, "i_thd", r.i_thd)
print("p_tot", r.p_tot, "q_tot", r.q_tot, "s_tot", r.s_tot, "pf_tot", r.pf_tot)
print("dpf", r.dpf)
-- analytic: P1 = 3 * 230 * 10 * cos30 = 5975.6 W, Q = 3 * 230 * 10 * sin30 = 3450 var.
-- The in-phase 5th harmonics add 3 * (0.03 * 230) * (0.05 * 10) = 10.4 W to p_tot,
-- since active power is the plain mean of v * i (5985.7 W measured);
-- q_tot is fundamental-only, so 3450 var. THDv = 3 %, THDi = 5 %, dpf = cos30 = 0.866.
