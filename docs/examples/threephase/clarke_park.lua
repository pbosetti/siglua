-- Clarke and Park of a balanced 230 V RMS set, then back.
local A = 230 * math.sqrt(2)
local th = 0.7                          -- electrical angle, rad
local abc = {A * math.cos(th), A * math.cos(th - 2 * math.pi / 3), A * math.cos(th + 2 * math.pi / 3)}

local c = sig.clarke(abc)               -- {alpha, beta, zero}
print("alpha, beta, zero", c)
print("|vector| (= peak A)", math.sqrt(c[1]^2 + c[2]^2), "A", A)

-- in a frame rotating with the voltage, d = A and q = 0
print("park at th", sig.park(abc, th))
print("park at th - 0.2 (misaligned)", sig.park(abc, th - 0.2))

-- power-invariant: vector length is sqrt(3/2) A
local cp = sig.clarke(abc, "power")
print("power-invariant length", math.sqrt(cp[1]^2 + cp[2]^2), "sqrt(1.5) A", math.sqrt(1.5) * A)

-- inverse transforms recover the phases
print("iclarke", sig.iclarke(c))
print("ipark", sig.ipark(sig.park(abc, th), th))
print("original", abc)
