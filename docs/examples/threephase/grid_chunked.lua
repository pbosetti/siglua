-- Same signal fed per sample and in 500-sample chunks (matrix, one row per phase).
local fs, w = 5000, 2 * math.pi * 50
local function sample(n, k)
  return 325.27 * math.cos(w * n / fs - k * 2 * math.pi / 3) + 2 * (math.random() - 0.5)
end
local N = 2 * fs
local x = {{}, {}, {}}
for n = 0, N - 1 do for k = 1, 3 do x[k][n + 1] = sample(n, k - 1) end end

local a = sig.grid{fs = fs}
for n = 1, N do a:push({x[1][n], x[2][n], x[3][n]}) end

local b = sig.grid{fs = fs}                       -- layout = "phases" is the default
local ev = 500
for s = 1, N, ev do
  local chunk = {}
  for k = 1, 3 do chunk[k] = table.move(x[k], s, s + ev - 1, 1, {}) end
  b:push(chunk, (s - 1) / fs)                     -- t of the first sample of the chunk
end

local ra, rb = a:get(), b:get()
print("per sample", ra.f, ra.v_rms, ra.cycles)
print("chunked   ", rb.f, rb.v_rms, rb.cycles)
