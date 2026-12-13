-- Run on a $date string field: the time carried by the data against the time the dashboard assigns.
accepts = "string"

local rate = sig.rate{alpha = 0.1}

function process(x, t)
  local td = sig.time(x) -- the device time, nil if x is not an ISO date-time
  if not td then return nil end
  rate:push(td)
  return {latency = t - td, fs = rate:fs(), jitter = rate:jitter()}
end

local s0 = sig.time("2026-01-01T12:00:00Z") -- @hide
local out -- @hide
for i = 0, 199 do -- @hide
  local dev = s0 + i * 0.02 + 0.0005 * math.sin(i) -- @hide
  local iso = os.date("!%Y-%m-%dT%H:%M:%S", math.floor(dev)) .. string.format("%.3fZ", dev % 1):sub(2) -- @hide
  out = process(iso, dev + 0.040 + 0.01 * math.random()) -- @hide
end -- @hide
print("latency", out.latency, "fs", out.fs, "jitter", out.jitter)
print("not a date:", process("hello", 0))
print("with offset:", sig.time("2026-01-01T12:00:00+02:00") - sig.time("2026-01-01T12:00:00Z"))
