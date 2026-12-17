-- Principal axes of 2D scattered points: eig of the sample covariance.
local c = sig.cov()
local th = math.pi / 6                       -- true major axis at 30 degrees
for i = 1, 2000 do
  local u, v = 3 * (math.random() + math.random() - 1), 0.5 * (math.random() + math.random() - 1)  -- along, across
  c:push({u * math.cos(th) - v * math.sin(th), u * math.sin(th) + v * math.cos(th)})
end
local e = sig.eig(c:cov())                   -- symmetric: ascending values
print("values", e.values)
local major = {e.vectors[1][2], e.vectors[2][2]}
print("major axis angle (deg)", math.deg(math.atan(major[2], major[1])))
print("std along axes", math.sqrt(e.values[2]), math.sqrt(e.values[1]))
print("non-symmetric, complex:", sig.eig({{0, -1}, {1, 0}}).values_im)
