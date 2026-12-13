-- Any length works: 12 is not a power of two, so Bluestein is used.
local n = 12
local x = {}
for i = 1, n do x[i] = math.sin(2 * math.pi * 2 * (i - 1) / n) end  -- 2 cycles
local re, im = sig.fft(x)               -- unscaled forward transform
print("|X[3]|", math.sqrt(re[3]^2 + im[3]^2))   -- bin k=2 is Lua index 3: A*n/2 = 6
print("|X[2]|", math.sqrt(re[2]^2 + im[2]^2))   -- other bins are ~0
local y = sig.ifft(re, im)              -- scaled by 1/n: recovers x
local err = 0
for i = 1, n do err = math.max(err, math.abs(y[i] - x[i])) end
print("max round-trip error < 1e-12:", err < 1e-12)
