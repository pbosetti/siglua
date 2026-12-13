-- Windowed-sinc FIR lowpass, 31 taps, 10 Hz at fs = 100 Hz.
local taps = sig.fir_design{type = "lp", n = 31, fc = 10, fs = 100}
local sum = 0
for _, h in ipairs(taps) do sum = sum + h end
print("taps", #taps, "sum", sum)
print("symmetric", taps[1] == taps[31])

local f = sig.fir{type = "lp", n = 31, fc = 10, fs = 100, window = "blackman"}
print("first output (history filled with x1)", f:push(7))

-- A 3 Hz sine comes out delayed by (n-1)/2 = 15 samples.
local g, ys = sig.fir{taps = taps}, {}
for i = 0, 99 do ys[i + 1] = g:push(math.sin(2 * math.pi * 3 * i / 100)) end
local err = 0
for i = 60, 100 do err = math.max(err, math.abs(ys[i] - math.sin(2 * math.pi * 3 * (i - 1 - 15) / 100))) end
print("max deviation from the delayed sine", err)

-- A custom filter: 4-sample moving average, written as taps.
local ma = sig.fir{taps = {0.25, 0.25, 0.25, 0.25}}
for _, x in ipairs{4, 8, 12, 16} do print(ma:push(x)) end
