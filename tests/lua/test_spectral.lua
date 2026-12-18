local function near(a, b, tol, msg)
  tol = tol or 1e-9
  assert(type(a) == "number" and math.abs(a - b) <= tol, (msg or "near") .. ": got " .. tostring(a) .. " expected " .. tostring(b))
end
-- fails(f, "kw1|kw2"): f must raise and the lowercased message must contain one keyword
local function fails(f, kws)
  local ok, err = pcall(f)
  assert(not ok, "expected an error")
  err = tostring(err):lower()
  for kw in kws:gmatch("[^|]+") do if err:find(kw, 1, true) then return end end
  error("error message lacks any of [" .. kws .. "]: " .. err)
end
local function arr(a, b, tol, msg)
  assert(#a == #b, (msg or "arr") .. ": length " .. #a .. " vs " .. #b)
  for i = 1, #a do near(a[i], b[i], tol, (msg or "arr") .. "[" .. i .. "]") end
end
local pi = math.pi
local function dft(re, im, sign)
  local n, R, I = #re, {}, {}
  for k = 0, n - 1 do
    local sr, si = 0, 0
    for j = 0, n - 1 do
      local a = sign * 2 * pi * j * k / n
      local c, s = math.cos(a), math.sin(a)
      sr = sr + re[j + 1] * c - im[j + 1] * s
      si = si + re[j + 1] * s + im[j + 1] * c
    end
    R[k + 1], I[k + 1] = sr, si
  end
  return R, I
end

for _, n in ipairs{6, 8} do
  local re, im, zi = {}, {}, {}
  for i = 1, n do re[i] = math.sin(i * 1.3) + i * 0.1; im[i] = math.cos(i * 0.4); zi[i] = 0 end
  local R, I = dft(re, zi, -1)
  local fr, fi = sig.fft(re)
  arr(fr, R, 1e-9, "fft real n=" .. n); arr(fi, I, 1e-9, "fft imag n=" .. n)
  R, I = dft(re, im, -1)
  fr, fi = sig.fft(re, im)
  arr(fr, R, 1e-9, "fft complex n=" .. n); arr(fi, I, 1e-9, "fft complex imag")
  local br, bi = sig.ifft(fr, fi)
  arr(br, re, 1e-9, "ifft round trip re"); arr(bi, im, 1e-9, "ifft round trip im")
end

-- amp: sine of amplitude 3 at bin k
local n, fs, k = 64, 200, 5
local x = {}
for i = 0, n - 1 do x[i + 1] = 3 * math.sin(2 * pi * k * i / n) end
local sp = sig.amp(x, fs)
assert(#sp.amp == n // 2 + 1 and #sp.f == n // 2 + 1)
near(sp.amp[k + 1], 3, 1e-9, "amp at bin"); near(sp.f[k + 1], k * fs / n, 1e-9, "f at bin")
near(sp.amp[k + 3], 0, 1e-9); near(sp.f[1], 0)
near(sig.amp(x, fs, "hann").amp[k + 1], 3, 0.3, "hann amp roughly preserved")
sp = sig.amp({1, 1, 1, 1}, 4)
near(sp.amp[1], 1, 1e-9, "DC amplitude")

-- windows
for _, kind in ipairs{"rect", "hann", "hamming", "blackman", "flattop", "kaiser"} do
  local w = sig.window(kind, 16)
  assert(#w == 16, kind)
  for i = 1, 16 do assert(type(w[i]) == "number" and w[i] == w[i]) end
end
for _, v in ipairs(sig.window("rect", 8)) do near(v, 1) end
local hn = sig.window("hann", 8)
for i = 1, 8 do near(hn[i], 0.5 - 0.5 * math.cos(2 * pi * (i - 1) / 8), 1e-12, "periodic hann") end
local hs = sig.window("hann", 8, true)
near(hs[1], 0, 1e-12); near(hs[8], 0, 1e-12, "symmetric hann ends at 0")
near(sig.window("hamming", 8)[1], 0.08, 1e-12)
near(sig.window("kaiser", 9, true, 5)[1], 1 / 27.239871823604442, 1e-12, "kaiser end is 1/I0(beta)")
near(sig.window("kaiser", 8, false, 0)[3], 1, 1e-12, "kaiser beta 0 is rect")
assert(not pcall(sig.window, "kaiser", 8, false, -1), "kaiser negative beta rejected")
near(sig.amp(x, fs, "kaiser", 14).amp[k + 1], 3, 0.6, "kaiser amp roughly preserved")

-- stft
local st = sig.stft{n = 8, hop = 4, window = "rect", fs = 8}
local frame
for i = 1, 7 do assert(st:push(2 * math.sin(2 * pi * (i - 1) / 8)) == nil, "nil until frame completes") end
assert(st:get() == nil)
frame = st:push(2 * math.sin(2 * pi * 7 / 8))
assert(type(frame) == "table" and #frame.f == 5 and #frame.amp == 5)
near(frame.amp[2], 2, 1e-9, "stft bin"); near(frame.f[2], 1, 1e-9)
for i = 9, 11 do assert(st:push(0) == nil) end
assert(st:push(0) ~= nil, "next frame after hop")
assert(st:get() ~= nil and #st:get().f == 5)
-- array input: amp is an array of arrays
local sa = sig.stft{n = 4, hop = 4, window = "rect"}
local res
for i = 1, 4 do res = sa:push({i, -i}) end
assert(type(res) == "table" and #res.amp == 2 and type(res.amp[1]) == "table" and #res.amp[1] == 3)
near(res.amp[1][1], 2.5, 1e-9, "DC of 1..4"); near(res.amp[2][1], 2.5, 1e-9, "amp is magnitude")
local sdb = sig.stft{n = 4, hop = 4, window = "rect", db = true}
for i = 1, 4 do res = sdb:push(1) end
near(res.amp[1], 0, 1e-9, "db of unit DC")

-- welch
local wl = sig.welch{n = 16, overlap = 8, window = "hann", fs = 16}
local out
for i = 1, 15 do assert(wl:push(math.sin(i)) == nil) end
out = wl:push(0.5)
assert(type(out) == "table" and #out.f == 9 and #out.psd == 9)
for i = 1, 9 do assert(out.psd[i] >= 0) end
assert(wl:get() ~= nil)

-- goertzel: 10 Hz amplitude 2, n=100 at fs=100 (integer cycles)
local gz = sig.goertzel{f = 10, n = 100, fs = 100}
local g
for i = 0, 98 do g = gz:push(2 * math.sin(2 * pi * 10 * i / 100)); assert(g ~= g, "NaN before first block") end
g = gz:push(2 * math.sin(2 * pi * 10 * 99 / 100))
near(g, 2, 1e-6, "goertzel amp"); near(gz:amp(), 2, 1e-6)

-- peakfreq
local pf = sig.amp(x, fs)
local f0, a0 = sig.peakfreq(pf.f, pf.amp)
near(f0, k * fs / n, 1e-6); near(a0, 3, 0.05)
-- off-bin tone: interpolation lands between bins, closer than a bin
local y = {}
for i = 0, 127 do y[i + 1] = math.sin(2 * pi * 10.4 * i / 128) end
local ps = sig.amp(y, 128, "hann")
f0 = sig.peakfreq(ps.f, ps.amp)
assert(math.abs(f0 - 10.4) < 0.2, "parabolic interpolation " .. f0)

print("ok test_spectral.lua")
