-- Decimation: filter every sample, emit one message in ten.
accepts = "number"

local N = 10
local lp = sig.butter{type = "lp", order = 4, fc = 5, fs = 1000}
local count = 0

function process(x, t)
  local y = lp:push(x) -- must see every sample, or its state would be wrong
  count = count + 1
  if count % N ~= 0 then return nil end -- nil: nothing is emitted
  return {lp = y}
end

local s0 = sig.time("2026-01-01T00:00:00Z") -- @hide
local sent, got = 0, nil -- @hide
for i = 0, 999 do -- @hide
  local x = math.sin(2 * math.pi * 2 * i / 1000) + 0.3 * (math.random() - 0.5) -- @hide
  local out = process(x, s0 + i / 1000) -- @hide
  if out then sent, got = sent + 1, out.lp end -- @hide
end -- @hide
print("1000 samples in, messages out:", sent, "last lp:", got)
