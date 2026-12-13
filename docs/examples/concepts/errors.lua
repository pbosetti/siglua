-- Errors are ordinary Lua errors: catch them with pcall where needed
print(pcall(sig.butter, {fc = 60, fs = 100}))      -- fc above fs/2
print(pcall(sig.mstats, {}))                        -- missing option
print(pcall(sig.butter, {type = "xx", fc = 1, fs = 100}))
local s = sig.stats()
print(pcall(function() return s:push(0 / 0) end))           -- NaN input
print(pcall(function() return s:push({{1, 2}, {3}}) end))   -- ragged matrix
print(pcall(function() return s:push(1, "yesterday") end))  -- bad time
