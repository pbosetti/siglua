print(sig.time("2024-06-01T12:34:56Z"))
print(string.format("%.1f", sig.time("2024-06-01 12:34:56.5")))        -- space separator, no zone = UTC
print(sig.time("2024-06-01t14:34:56+02:00"))    -- same instant as the first line
print(sig.time("2024-06-01T14:34:56+0200"))
print(sig.time(12.5))                            -- numbers pass through
print(sig.time("hello"), sig.time("2024-06-01")) -- not a date-time: nil
local p = sig.peaks{delta = 1}
p:push(0, "2024-06-01T00:00:00Z")                -- every push accepts such strings
