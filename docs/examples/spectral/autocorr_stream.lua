-- 1000 samples of white noise, then 1000 of AR(1) with phi = 0.8.
local function gauss() return math.sqrt(-2 * math.log(1 - math.random())) * math.cos(2 * math.pi * math.random()) end
local ac = sig.autocorr{n = 250, maxlag = 5, hop = 250}
local prev, frame = 0, 0
for i = 1, 2000 do
  local v = gauss()
  if i > 1000 then v = 0.8 * prev + v end
  prev = v
  local res = ac:push(v)
  if res then -- one result per completed frame
    frame = frame + 1
    print("frame", frame, "samples", i, "acf[1]", res.acf[2], "significant", math.abs(res.acf[2]) > res.ci)
  end
end
print("ci", ac:get().ci)
