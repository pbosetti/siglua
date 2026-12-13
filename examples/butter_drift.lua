-- Butterworth low-pass (4th order, 2 Hz at 100 Hz sampling) of a number, or of
-- each element of an array, plus a drift detector on the raw value. Run it on a
-- field, then plot lp in a Time series with the raw field, and p / drifted in
-- another Time series. Set fs to the field's real sample rate.
accepts = {"number", "array"}

local fs = 100
local lp = sig.butter{type = "lp", order = 4, fc = 2, fs = fs}
local dr = sig.drift{bufpow = 4, alpha = 0.01}

function process(x, t)
  dr:push(x)
  return {lp = lp:push(x), p = dr:p(), drifted = dr:drifted()}
end
