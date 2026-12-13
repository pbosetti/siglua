-- A noisy level that jumps at t = 10 s; the EW mean +/- std follows it
local function gauss() return math.sqrt(-2 * math.log(1 - math.random())) * math.cos(2 * math.pi * math.random()) end
local e = sig.ewma{tau = 1.5, fs = 50}
local t, raw, mean, hi, lo = {}, {}, {}, {}, {} -- @hide
for i = 0, 1000 do
  local ti = i / 50
  local x = (ti < 10 and 0 or 3) + 0.5 * gauss()
  e:push(x)
  t[#t + 1], raw[#raw + 1] = ti, x -- @hide
  mean[#mean + 1], hi[#hi + 1], lo[#lo + 1] = e:mean(), e:mean() + e:std(), e:mean() - e:std() -- @hide
end
print("mean", e:mean(), "std", e:std())
save({t = t, raw = raw, mean = mean, upper = hi, lower = lo}, {"t", "raw", "mean", "upper", "lower"}) -- @hide
