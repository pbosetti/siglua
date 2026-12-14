-- Instantaneous p and q over a 100 ms chunk (a dashboard message): balanced
-- load plus a single-phase 2 kW load on phase a that makes p pulsate.
local fs, w = 10000, 2 * math.pi * 50
local g = sig.grid{fs = fs, currents = true}
local function chunk(n0, n)
  local m = {{}, {}, {}, {}, {}, {}}
  for j = 1, n do
    local t = (n0 + j - 1) / fs
    for k = 0, 2 do
      local th = w * t - k * 2 * math.pi / 3
      m[k + 1][j] = 325.27 * math.cos(th)
      m[k + 4][j] = 10 * math.cos(th - math.rad(20)) + (k == 0 and 8.7 * math.cos(th) or 0)
    end
  end
  return m
end
for c = 0, 4 do g:push(chunk(c * 1000, 1000), c * 1000 / fs) end
local C = {t = {}, p = {}, q = {}}                     -- @hide
local ins = g:inst()
print("samples in inst()", #ins.p)
local sp, sq = sig.stats(), sig.stats()
for j = 1, #ins.p do
  sp:push(ins.p[j]); sq:push(ins.q[j])
  C.t[j], C.p[j], C.q[j] = j / fs, ins.p[j], ins.q[j]  -- @hide
end
print("p mean", sp:mean(), "min", sp:min(), "max", sp:max())
print("q mean", sq:mean(), "min", sq:min(), "max", sq:max())
print("p_tot (cycle mean)", g:get().p_tot)
save(C, {"t", "p", "q"})                               -- @hide
