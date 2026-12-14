-- AR(2): x[t] = 0.5 x[t-1] - 0.3 x[t-2] + e[t], 2000 samples.
local function gauss() return math.sqrt(-2 * math.log(1 - math.random())) * math.cos(2 * math.pi * math.random()) end
local x, a, b = {}, 0, 0
for i = 1, 2000 do
  local v = 0.5 * a - 0.3 * b + gauss()
  x[i] = v
  a, b = v, a
end
local maxlag = 20
local ac = sig.acf(x, maxlag)
local pc = sig.pacf(x, maxlag)
-- the 95% band for white noise: |r| < 1.96/sqrt(n) is "not significant"
local ci = 1.96 / math.sqrt(#x)
print("ci", ci)
print("acf  lags 0..5", {table.unpack(ac.r, 1, 6)})
print("pacf lags 0..5", {table.unpack(pc.r, 1, 6)})
-- theory: pacf(1) = phi1/(1-phi2) = 0.385, pacf(2) = phi2 = -0.3, then ~0
local out = 0
for k = 4, maxlag + 1 do if math.abs(pc.r[k]) > ci then out = out + 1 end end
print("pacf beyond lag 2 outside the band", out, "of", maxlag - 2)
local ci_col = {}
for i = 1, #ac.lag do ci_col[i] = ci end -- @hide
save({lag = ac.lag, acf = ac.r, pacf = pc.r, ci = ci_col}, {"lag", "acf", "pacf", "ci"}) -- @hide
