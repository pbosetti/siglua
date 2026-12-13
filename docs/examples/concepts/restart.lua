local s = sig.stats()
print(s:count())                  -- nil: nothing pushed yet
s:push(1); s:push(3)
print(s:count(), s:mean())
s:push({10, 20})                  -- a new shape: a fresh object per channel
print(s:count(), s:mean())
s:reset()                         -- back to the state after construction
print(s:count())
