-- Microbenchmarks for siglua. Run: siglua_run bench/bench.lua
local clock = os.clock
local NCH = 100

-- pre-built inputs: 64 scalars and 64 arrays of NCH values (cycled)
local scal, arrs = {}, {}
for i = 1, 64 do
  scal[i] = math.sin(i * 0.37) + 0.1 * (i % 5)
  local a = {}
  for c = 1, NCH do a[c] = math.sin(i * 0.37 + c) + 0.1 * ((i + c) % 5) end
  arrs[i] = a
end

-- name, constructor, pushes for scalar (array uses a tenth, heavy ones are passed smaller)
local cases = {
  {"stats",            function() return sig.stats() end, 200000},
  {"mstats n=64",      function() return sig.mstats{n = 64} end, 200000},
  {"stats n=64",       function() return sig.stats{n = 64} end, 200000},
  {"mstats n=4096",    function() return sig.mstats{n = 4096} end, 100000},
  {"stats n=4096",     function() return sig.stats{n = 4096} end, 100000},
  {"ewma",             function() return sig.ewma{alpha = 0.1} end, 200000},
  {"butter lp o4",     function() return sig.butter{type = "lp", order = 4, fc = 10, fs = 100} end, 200000},
  {"fir n=63",         function() return sig.fir{type = "lp", n = 63, fc = 10, fs = 100} end, 200000},
  {"median n=31",      function() return sig.median{n = 31} end, 100000},
  {"savgol n=21",      function() return sig.savgol{n = 21, order = 2} end, 200000},
  {"schmitt",          function() return sig.schmitt{lo = -0.3, hi = 0.3} end, 200000},
  {"stft 1024/256",    function() return sig.stft{n = 1024, hop = 256} end, 100000, true},
  {"welch n=1024",     function() return sig.welch{n = 1024} end, 100000, true},
  {"autocorr n=1024",  function() return sig.autocorr{n = 1024, maxlag = 64, hop = 256} end, 100000, true},
}

local function run(ctor, inputs, N, frames)
  local obj, k, nf = ctor(), #inputs, 0
  for i = 1, 200 do obj:push(inputs[i % k + 1]) end -- warm up
  local t0 = clock()
  for i = 1, N do
    if obj:push(inputs[i % k + 1]) ~= nil and frames then nf = nf + 1 end
  end
  return (clock() - t0) * 1e9 / N, (clock() - t0) * 1e9 / math.max(nf, 1)
end

print(string.format("%-16s %8s %12s %16s %12s", "name", "channels", "ns/push", "ns/chan-sample", "ns/frame"))
for _, c in ipairs(cases) do
  for _, ch in ipairs{1, NCH} do
    local inputs = (ch == 1) and scal or arrs
    local N = (ch == 1) and c[3] or c[3] // 10
    local per, perframe = run(c[2], inputs, N, c[4])
    print(string.format("%-16s %8d %12.0f %16.1f %12s", c[1], ch, per, per / ch,
      c[4] and string.format("%.0f", perframe) or "-"))
  end
end

print()
for _, n in ipairs{1024, 1000} do
  local re = {}
  for i = 1, n do re[i] = math.sin(i * 0.1) end
  local reps = 500
  sig.fft(re)
  local t0 = clock()
  for _ = 1, reps do sig.fft(re) end
  print(string.format("sig.fft n=%d: %.1f us/call", n, (clock() - t0) * 1e6 / reps))
end

for _, n in ipairs{1024, 1000} do
  local v = {}
  for i = 1, n do v[i] = math.sin(i * 0.1) + 0.01 * (i % 7) end
  local reps = 500
  for _, f in ipairs{"acf", "pacf"} do
    sig[f](v, 64)
    local t0 = clock()
    for _ = 1, reps do sig[f](v, 64) end
    print(string.format("sig.%s n=%d maxlag=64: %.1f us/call", f, n, (clock() - t0) * 1e6 / reps))
  end
end

-- three-phase: 10 kHz, 6 channels (V and I), published in chunks of 500 samples
do
  local fs, n = 10000, 500
  local rows = {{}, {}, {}, {}, {}, {}}
  for j = 1, n do
    local th = 2 * math.pi * 50 * j / fs
    for k = 0, 2 do
      rows[k + 1][j] = 325 * math.cos(th - k * 2 * math.pi / 3)
      rows[k + 4][j] = 14 * math.cos(th - k * 2 * math.pi / 3 - 0.5)
    end
  end
  for _, cur in ipairs{false, true} do
    local g = sig.grid{fs = fs, currents = cur, vnom = 230}
    local x = cur and rows or {rows[1], rows[2], rows[3]}
    local reps = 100
    g:push(x)
    local t0 = clock()
    for _ = 1, reps do g:push(x); g:get() end
    print(string.format("sig.grid %s chunk %d @ %d Hz: %.0f us/chunk, %.0f ns/sample",
      cur and "V+I" or "V  ", n, fs, (clock() - t0) * 1e6 / reps, (clock() - t0) * 1e9 / (reps * n)))
  end
end

-- adaptive filters and Kalman (one push = one sample)
do
  local reps = 100000
  local function time(name, obj, f)
    local t0 = clock()
    for i = 1, reps do f(obj, i) end
    print(string.format("%-28s %6.0f ns/push", name, (clock() - t0) * 1e9 / reps))
  end
  time("sig.lms n=16 (delay line)", sig.lms{n = 16}, function(o, i) o:push(scal[i % 64 + 1], scal[(i + 3) % 64 + 1]) end)
  if sig.rls then
    time("sig.rls n=16 (delay line)", sig.rls{n = 16}, function(o, i) o:push(scal[i % 64 + 1], scal[(i + 3) % 64 + 1]) end)
    local cv = sig.kalman{F = {{1, 0, 0.1, 0}, {0, 1, 0, 0.1}, {0, 0, 1, 0}, {0, 0, 0, 1}},
                          H = {{1, 0, 0, 0}, {0, 1, 0, 0}}, Q = {{1e-3, 0, 0, 0}, {0, 1e-3, 0, 0}, {0, 0, 1e-3, 0}, {0, 0, 0, 1e-3}},
                          R = {{0.25, 0}, {0, 0.25}}}
    local z = {0, 0}
    time("sig.kalman n=4 m=2", cv, function(o, i) z[1], z[2] = scal[i % 64 + 1], scal[(i + 7) % 64 + 1]; o:push(z) end)
    local k1 = sig.kalman{F = 1, H = 1, Q = 1e-4, R = 0.1}
    time("sig.kalman scalar", k1, function(o, i) o:push(scal[i % 64 + 1]) end)
  end
end
