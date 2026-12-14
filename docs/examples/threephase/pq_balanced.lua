-- Instantaneous p and q of balanced 230 V / 10 A, current lagging by 30 degrees.
local V, I, phi = 230 * math.sqrt(2), 10 * math.sqrt(2), math.rad(30)
local function abc(A, th)
  return {A * math.cos(th), A * math.cos(th - 2 * math.pi / 3), A * math.cos(th + 2 * math.pi / 3)}
end

for _, th in ipairs{0.1, 0.9, 2.0} do
  local p, q = sig.pq(abc(V, th), abc(I, th - phi))
  print(string.format("th=%.1f", th), "p", p, "q", q)  -- constant, whatever the angle
end

print("3 Vrms Irms cos(phi)", 3 * 230 * 10 * math.cos(phi))
print("3 Vrms Irms sin(phi)", 3 * 230 * 10 * math.sin(phi))
