-- White noise (variance 1) plus a 100 Hz tone, 1 kHz sampling.
local fs, n = 1000, 256
local w = sig.welch{n = n, overlap = 128, window = "hann", fs = fs}
local stats = sig.stats()
local psd
for i = 1, 20000 do
  local g = math.sqrt(-2 * math.log(1 - math.random())) * math.cos(2 * math.pi * math.random())
  local noise = g                       -- N(0,1)
  psd = w:push(noise + 0.5 * math.sin(2 * math.pi * 100 * (i - 1) / fs)) or psd
  stats:push(noise + 0.5 * math.sin(2 * math.pi * 100 * (i - 1) / fs))
end
-- Parseval: integrating the one-sided PSD (df = fs/n) gives the variance
local total = 0
for k = 1, #psd.psd do total = total + psd.psd[k] end
print("sum(psd)*fs/n", total * fs / n)
print("variance", stats:var())
print("noise floor (units^2/Hz)", psd.psd[10], "expected", 2 / fs)
local f = sig.peakfreq(psd.f, psd.psd)
print("tone at", f)
save({f = psd.f, psd = psd.psd}, {"f", "psd"}) -- @hide
