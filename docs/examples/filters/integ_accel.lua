-- Integrate acceleration to velocity twice with irregular timestamps (ISO strings).
-- Constant acceleration 2 m/s^2 for 1 s: v = 2 t, position = t^2.
local vel, pos = sig.integ(), sig.integ()
local stamps = {"2024-06-01T12:00:00Z", "2024-06-01T12:00:00.2Z",
                "2024-06-01T12:00:00.5Z", "2024-06-01T12:00:01Z"}
for _, s in ipairs(stamps) do
  local v = vel:push(2, s)
  print(s, "v", v, "pos", pos:push(v, s))
end
-- Without timestamps the sample clock advances by 1/fs.
local d, i = sig.deriv{fs = 10}, sig.integ{fs = 10}
for _, x in ipairs{0, 1, 4, 9} do print("deriv", d:push(x), "integ", i:push(x)) end
