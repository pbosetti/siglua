-- Solve A x = b, check the residual, and invert A.
local A = {{4, -2, 1}, {-2, 4, -2}, {1, -2, 4}}
local b = {11, -16, 17}

local x = sig.solve(A, b)            -- b is an array, so x is an array
print("x", x)
print("A x - b", sig.mul(A, x))       -- should reproduce b
local Ai = sig.inv(A)
print("det", sig.det(A))
local I, dev = sig.mul(A, Ai), 0
for i = 1, 3 do for j = 1, 3 do dev = math.max(dev, math.abs(I[i][j] - (i == j and 1 or 0))) end end
print("max |A inv(A) - I|", dev)
print("singular inv", sig.inv({{1, 2}, {2, 4}}))
print("transpose of an array", sig.transpose({1, 2, 3}))
