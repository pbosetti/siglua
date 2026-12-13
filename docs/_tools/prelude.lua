-- Helpers installed in the environment of every documentation example. They
-- are not shown in the docs: `print` formats numbers and tables compactly,
-- `save` writes the data of a plot.
local M = {}

local function fmtnum(v)
  if v ~= v then return "nan" end
  if v == math.huge then return "inf" end
  if v == -math.huge then return "-inf" end
  if math.type(v) == "integer" then return string.format("%d", v) end
  if v == math.floor(v) and math.abs(v) < 1e15 then return string.format("%.0f", v) end
  if math.abs(v) >= 1e6 and math.abs(v) < 1e15 then -- epoch times: keep the fraction
    return (string.format("%.6f", v):gsub("0+$", ""))
  end
  return string.format("%.6g", v)
end

-- Numbers with 6 significant digits; arrays as {a, b, ...} (long ones cut in
-- the middle); matrices as nested arrays; records with sorted keys.
local function fmt(v, depth)
  depth = depth or 0
  local t = type(v)
  if t == "number" then return fmtnum(v) end
  if t == "string" then return depth > 0 and string.format("%q", v) or v end
  if t ~= "table" then return tostring(v) end
  local n = #v
  if n > 0 then
    local parts = {}
    if n > 10 then
      for i = 1, 4 do parts[#parts + 1] = fmt(v[i], depth + 1) end
      parts[#parts + 1] = "..."
      for i = n - 1, n do parts[#parts + 1] = fmt(v[i], depth + 1) end
      return "{" .. table.concat(parts, ", ") .. "} (" .. n .. " values)"
    end
    for i = 1, n do parts[#parts + 1] = fmt(v[i], depth + 1) end
    return "{" .. table.concat(parts, ", ") .. "}"
  end
  local keys = {}
  for k in pairs(v) do keys[#keys + 1] = tostring(k) end
  table.sort(keys)
  local parts = {}
  for _, k in ipairs(keys) do parts[#parts + 1] = k .. " = " .. fmt(v[k], depth + 1) end
  return "{" .. table.concat(parts, ", ") .. "}"
end

-- Installs print and save in `env`; output lines go to `out`.
function M.install(env, out, page, name)
  env.print = function(...)
    local parts = {}
    for i = 1, select("#", ...) do parts[i] = fmt((select(i, ...))) end
    out[#out + 1] = table.concat(parts, "  ")
  end
  -- save(columns, order [, suffix]): columns maps names to equal-length
  -- arrays; order lists the names. Writes _data/<page>/<name>[-suffix].csv.
  env.save = function(columns, order, suffix)
    local file = "_data/" .. page .. "/" .. name .. (suffix and ("-" .. suffix) or "") .. ".csv"
    local f = assert(io.open(file, "w"))
    f:write(table.concat(order, ","), "\n")
    for i = 1, #columns[order[1]] do
      local row = {}
      for j, k in ipairs(order) do
        local v = columns[k][i]
        row[j] = (v == nil or v ~= v) and "" or string.format("%.10g", v)
      end
      f:write(table.concat(row, ","), "\n")
    end
    f:close()
  end
  -- script(name): loads the dashboard script ../examples/<name>.lua in a
  -- fresh environment, as the dashboard does, and returns that environment
  -- (env.process, env.accepts, ...).
  env.script = function(sname)
    local e = setmetatable({}, {__index = _G})
    e.print = env.print
    assert(loadfile("../examples/" .. sname .. ".lua", "t", e))()
    return e
  end
end

return M
