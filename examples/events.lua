-- Event detection on a number: frequency from zero crossings, peaks and
-- valleys (+1 / -1 when confirmed, delta 0.5), and a Schmitt trigger state.
-- Run it on a number field, then plot freq in a Time series and peak, state in
-- another. Tune delta, lo and hi to the signal's amplitude.
accepts = "number"

local zc = sig.zerocross{level = 0, hyst = 0.1}
local pk = sig.peaks{delta = 0.5}
local sc = sig.schmitt{lo = -0.3, hi = 0.3}

function process(x, t)
  zc:push(x, t)
  return {freq = zc:freq(), peak = pk:push(x, t), state = sc:push(x, t)}
end
