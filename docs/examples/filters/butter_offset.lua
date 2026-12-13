-- A signal sitting at 1000 with a little noise. The filter starts in the
-- steady state of its first sample, so there is no start-up transient.
local f = sig.butter{type = "lp", order = 4, fc = 1, fs = 100}
local first = f:push(1000)
local worst = 0
for _ = 1, 500 do
  local y = f:push(1000 + (math.random() - 0.5) * 0.2)
  worst = math.max(worst, math.abs(y - 1000))
end
print("first output", first)
print("max deviation from 1000", worst)
