-- Step response sampled at irregular times: the result matches the exact
-- exponential, whatever the spacing between samples.
local tau = 0.5
local lp = sig.lowpass{tau = tau}
local t, out = 0, {}
lp:push(0, t)                          -- first sample initialises the state
for _, dt in ipairs{0.1, 0.4, 0.05, 1.0, 0.25} do
  t = t + dt
  out[#out + 1] = lp:push(1, t)        -- unit step applied at t = 0
  print(string.format("t=%.2f", t), out[#out], 1 - math.exp(-t / tau))
end
local hp = sig.highpass{fc = 1, fs = 100}
print("highpass first sample", hp:push(5))
