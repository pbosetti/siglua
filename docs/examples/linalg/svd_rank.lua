-- SVD of a matrix with a dependent column: rank and condition number.
local A = {{1, 2, 3}, {4, 5, 6}, {7, 8, 9}, {10, 11, 12}}   -- col3 = 2 col2 - col1
local d = sig.svd(A)
print("singular values", d.s)
local tol = d.s[1] * 4 * 2.2e-16
local rank = 0
for _, s in ipairs(d.s) do if s > tol then rank = rank + 1 end end
print("rank", rank, "cond of the leading 2", d.s[1] / d.s[2])
-- rebuild A = u diag(s) v'
local US = {}
for i = 1, #d.u do
  US[i] = {}
  for j = 1, #d.s do US[i][j] = d.u[i][j] * d.s[j] end
end
local R = sig.mul(US, sig.transpose(d.v))
print("rebuilt row 4", R[4])
