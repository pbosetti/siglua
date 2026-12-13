-- DTMF "5" is 770 Hz + 1336 Hz at fs = 8 kHz; n = 205 is the classic block length.
local fs, n = 8000, 205
local lo, hi = sig.goertzel{f = 770, n = n, fs = fs}, sig.goertzel{f = 1336, n = n, fs = fs}
local off = sig.goertzel{f = 941, n = n, fs = fs}   -- a row/column that is not present
for i = 1, n do
  local t = (i - 1) / fs
  local x = 0.5 * math.sin(2 * math.pi * 770 * t) + 0.5 * math.cos(2 * math.pi * 1336 * t + 0.7)
  lo:push(x); hi:push(x); off:push(x)
end
print("770 Hz", lo:amp())
print("1336 Hz", hi:amp(), "phase", hi:phase())   -- cosine phase 0.7 at block start
print("941 Hz", off:amp())
