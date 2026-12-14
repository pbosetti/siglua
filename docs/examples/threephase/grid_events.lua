-- Sag on phase b (to 70 % for 0.2 s) then an interruption of all phases (0.3 s).
local fs, w = 10000, 2 * math.pi * 50
local g = sig.grid{fs = fs, vnom = 230}               -- thresholds 0.9 / 1.1 / 0.1, hyst 0.02
local C = {t = {}, a = {}, b = {}, c = {}}            -- @hide
local function gain(k, t)
  if t >= 0.5 and t < 0.7 and k == 1 then return 0.7 end
  if t >= 1.2 and t < 1.5 then return 0.02 end
  return 1
end
for n = 0, 2 * fs - 1 do
  local t, s = n / fs, {}
  for k = 0, 2 do
    s[k + 1] = gain(k, t) * 325.27 * math.cos(w * t - k * 2 * math.pi / 3) + 0.5 * (math.random() - 0.5)
  end
  g:push(s)
  local r = n % 50 == 0 and g:get()                   -- @hide
  if r then C.t[#C.t + 1], C.a[#C.a + 1], C.b[#C.b + 1], C.c[#C.c + 1] = t, r.urms_half[1], r.urms_half[2], r.urms_half[3] end -- @hide
end
for _, e in ipairs(g:events()) do
  print(e.type, string.format("t=%.3f", e.t), string.format("duration=%.3f", e.duration),
        string.format("extreme=%.3f", e.extreme), "phases", e.phases)
end
print("pending after call", #g:events())
save(C, {"t", "a", "b", "c"})                         -- @hide
