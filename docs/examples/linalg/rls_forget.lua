-- RLS with forgetting follows a parameter that changes: y = a u + b, a jumps 1 -> 3 at k = 500.
local mem = sig.rls{n = 2, lambda = 0.98}      -- memory ~ 50 samples
local full = sig.rls{n = 2, lambda = 1}        -- remembers everything
local C = {k = {}, a_forget = {}, a_full = {}}  -- @hide
for k = 1, 1000 do
  local u = math.random() * 2 - 1
  local a = k <= 500 and 1 or 3
  local y = a * u + 0.5 + 0.05 * (math.random() * 2 - 1)
  mem:push({u, 1}, y)                           -- array: regressors {u, 1}
  full:push({u, 1}, y)
  C.k[k], C.a_forget[k], C.a_full[k] = k, mem:weights()[1], full:weights()[1]   -- @hide
  if k == 500 or k == 550 or k == 1000 then print("k", k, "a (lambda .98)", mem:weights()[1], "a (lambda 1)", full:weights()[1]) end
end
save(C, {"k", "a_forget", "a_full"})            -- @hide
print("final weights {a, b}", mem:weights())
