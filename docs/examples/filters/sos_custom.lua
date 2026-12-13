-- Sections as exported by scipy.signal.butter(2, 0.1, output="sos") or
-- MATLAB's [z,p,k] -> zp2sos: {b0, b1, b2, a0, a1, a2}. Here the numbers come
-- from sig.butter itself so that we can compare the two objects.
local ref = sig.butter{type = "lp", order = 2, fc = 5, fs = 100}
local sections = ref:sos()
print("sections", sections)

local mine = sig.sos(sections)
-- a0 does not have to be 1: scaling a section by 2 changes nothing.
local scaled = sig.sos{{2 * sections[1][1], 2 * sections[1][2], 2 * sections[1][3],
                        2, 2 * sections[1][5], 2 * sections[1][6]}}
local d1, d2 = 0, 0
for i = 1, 200 do
  local x = math.sin(0.3 * i) + (math.random() - 0.5)
  local y = ref:push(x)
  d1 = math.max(d1, math.abs(mine:push(x) - y))
  d2 = math.max(d2, math.abs(scaled:push(x) - y))
end
print("max difference", d1, d2)
print("gain at DC, 5 Hz", (mine:response(0, 100)), (mine:response(5, 100)))  -- sig.sos has no sample rate: pass fs
