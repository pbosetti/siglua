-- Per-axis low-pass of an array [ax, ay, az], and the norm of the filtered vector.
accepts = "array"

local lp = sig.butter{type = "lp", order = 2, fc = 5, fs = 100} -- one filter, every element is a channel

function process(x, t)
  local y = lp:push(x) -- array in, array out
  return {lp = y, norm = sig.norm(y)}
end

local s0 = sig.time("2026-01-01T00:00:00Z") -- @hide
local last -- @hide
for i = 0, 299 do -- @hide
  local tt = i / 100 -- @hide
  last = process({0.5 * math.sin(2 * math.pi * tt) + 0.1 * (math.random() - 0.5), 0.1 * (math.random() - 0.5), 9.81 + 0.1 * (math.random() - 0.5)}, s0 + tt) -- @hide
end -- @hide
print("lp", last.lp)
print("norm", last.norm)
local x = {1, 2, 3} -- a change of shape restarts the filter (fresh state)
print("3 axes", process(x, s0).lp, "then 2 axes", process({4, 5}, s0).lp)
