-- Power-quality monitor on a field {"v": [[va...], [vb...], [vc...]]} sampled at 5 kHz, 100 ms per message.
accepts = "matrix"

local g = sig.grid{fs = 5000, vnom = 230}   -- created once; layout "phases": one row per phase

function process(x, t)
  g:push(x, t)                              -- t: time of the first sample of the chunk
  local r = g:get()
  if not r then return nil end              -- nothing before the first complete cycle
  for _, e in ipairs(g:events()) do
    print(e.type, e.phases, e.duration, e.extreme) -- last line shown in the Scripts panel
  end
  return {f = r.f, v_rms = r.v_rms, thd = r.v_thd and r.v_thd[1], unb = r.v_unb}
end

local t0 = sig.time("2026-01-01T00:00:00Z") -- @hide
local w, out = 2 * math.pi * 50, nil        -- @hide
for m = 0, 19 do -- @hide
  local x = {{}, {}, {}} -- @hide
  for j = 1, 500 do -- @hide
    local tt = (m * 500 + j - 1) / 5000 -- @hide
    local sag = (tt >= 0.8 and tt < 1.0) and 0.8 or 1 -- @hide
    for k = 0, 2 do x[k + 1][j] = sag * 325.27 * math.cos(w * tt - k * 2 * math.pi / 3) + 0.5 * (math.random() - 0.5) end -- @hide
  end -- @hide
  out = process(x, t0 + m * 0.1) or out -- @hide
end -- @hide
print("f", out.f, "v_rms", out.v_rms, "thd", out.thd, "unb", out.unb)
