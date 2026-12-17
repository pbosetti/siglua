-- Identify an unknown FIR system with RLS: the input goes through the delay line.
local truth = {0.5, -0.3, 0.2, 0.1}
local f = sig.rls{n = 4, lambda = 1}          -- stationary system: no forgetting
local x1 = {0, 0, 0, 0}
for k = 1, 300 do
  local x = math.random() * 2 - 1
  table.insert(x1, 1, x); x1[5] = nil
  local d = 0
  for i = 1, 4 do d = d + truth[i] * x1[i] end
  d = d + 0.01 * (math.random() - 0.5)
  local yhat, e = f:push(x, d)
  if k == 1 or k == 10 or k == 300 then print("k", k, "|e|", math.abs(e)) end
end
print("weights", f:weights())
print("truth  ", truth)
