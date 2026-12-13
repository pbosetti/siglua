-- Fixed alpha: one update per sample, no time needed
local e = sig.ewma{alpha = 0.1}
for i = 1, 50 do e:push(10) end
e:push(20)                       -- a step of +10 enters with weight alpha
print("mean after step", e:mean())  -- 10 + 0.1 * 10
print("std", e:std())

-- Time constant: alpha follows from the timestamps, alpha = 1 - exp(-dt/tau)
local f = sig.ewma{tau = 5, fs = 100}   -- dt = 10 ms when no time is given
f:push(0)
f:push(1)
print("alpha(dt=10ms)", f:mean(), 1 - math.exp(-0.01 / 5))

local g = sig.ewma{tau = 5}
g:push(0, 0.0)
g:push(1, 5.0)                   -- one tau later: weight 1 - exp(-1) = 0.632
print("after dt = tau", g:mean())
g:push(1, 5.0)                   -- dt = 0 -> alpha = 0: nothing changes
print("after dt = 0", g:mean())
