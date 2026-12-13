-- tilt of a device from the accelerometer (m/s^2); gravity points down when at rest
local a = {1.7, 0.4, 9.6}
local g = {0, 0, 1}
local cosang = sig.dot(a, g) / (sig.norm(a) * sig.norm(g))
print("norm", sig.norm(a))
print("tilt (deg)", math.deg(math.acos(cosang)))
-- axis to rotate the device around to bring it level
print("axis", sig.cross(a, g))
print(sig.dot({1, 0, 0}, {0, 1, 0}), sig.cross({1, 0, 0}, {0, 1, 0}))
