-- Two correlated channels: y = 0.8 x + noise
local function gauss() return math.sqrt(-2 * math.log(1 - math.random())) * math.cos(2 * math.pi * math.random()) end
local c = sig.cov()
for i = 1, 5000 do
  local x = 2 * gauss()
  c:push({x, 0.8 * x + 0.5 * gauss()})   -- one call per 2-vector
end
print("count", c:count())
print("mean", c:mean())
print("cov", c:cov())    -- true: {{4, 3.2}, {3.2, 2.81}}
print("corr", c:corr())  -- true off-diagonal: 3.2 / (2 * 1.676) = 0.955
