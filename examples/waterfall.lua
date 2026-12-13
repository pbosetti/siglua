-- Spectrogram of a number with sig.stft: every 16 samples the spectrum (dB) of
-- the last 128 samples becomes a new row of a 64-row matrix. Run it on a
-- number field and show waterfall in a Heatmap.
accepts = "number"

local ROWS = 64
local st = sig.stft{n = 128, hop = 16, window = "hann", db = true}
local rows = {}

function process(x, t)
  local s = st:push(x, t)
  if not s then return nil end
  rows[#rows + 1] = s.amp
  if #rows > ROWS then table.remove(rows, 1) end
  return {waterfall = rows}
end
