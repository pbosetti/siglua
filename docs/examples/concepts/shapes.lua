-- One object, three shapes: each element is an independent channel
local s = sig.stats()
print(s:push(2))              -- a number in, a number out
local m = sig.stats()
m:push({1, 10})
print(m:push({3, 30}))        -- an array in, an array out
local g = sig.stats()
g:push({{1, 2}, {3, 4}})
print(g:push({{3, 4}, {5, 6}}))  -- a matrix in, a matrix out
local t, x = {}, {} -- @hide
for i = 1, 5 do t[i] = i; x[i] = i * i end -- @hide
save({t = t, x = x}, {"t", "x"}) -- @hide
