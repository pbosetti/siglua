-- Runs the documentation examples, from the docs/ folder:
--   siglua_run _tools/run_examples.lua [prefix ...]
-- (only the examples whose path starts with a prefix, e.g. examples/filters).
-- Each examples/<page>/<name>.lua runs in its own environment, with the
-- random generator seeded at 42, and produces _gen/<page>/<name>.md: the
-- code (lines ending in "-- @hide" left out) and what it printed. Plot data
-- goes to _data/<page>/ through save(). The dashboard scripts of ../examples
-- become _gen/scripts/<name>.md (code only). Exits non-zero if any example fails.
local prelude = dofile("_tools/prelude.lua")

local function selected(file)
  if #arg == 0 then return true end
  for i = 1, #arg do
    if file:sub(1, #arg[i]) == arg[i] then return true end
  end
  return false
end

local function write(path, text)
  local f = assert(io.open(path, "w"))
  f:write(text)
  f:close()
end

local function run(file, page, name)
  local src = assert(io.open(file)):read("a")
  local out = {}
  local env = setmetatable({}, {__index = _G})
  prelude.install(env, out, page, name)
  math.randomseed(42)
  local chunk, err = load(src, "@" .. file, "t", env)
  if not chunk then return false, err end
  local ok, e = xpcall(chunk, debug.traceback)
  if not ok then return false, e end

  local code = {}
  for line in (src .. "\n"):gmatch("(.-)\r?\n") do
    if not line:find("%-%-%s*@hide%s*$") then code[#code + 1] = line end
  end
  while code[#code] == "" do code[#code] = nil end
  local md = {"```lua", table.concat(code, "\n"), "```", ""}
  if #out > 0 then
    md[#md + 1] = "::: {.example-output}"
    md[#md + 1] = "```text"
    md[#md + 1] = table.concat(out, "\n")
    md[#md + 1] = "```"
    md[#md + 1] = ":::"
    md[#md + 1] = ""
  end
  write("_gen/" .. page .. "/" .. name .. ".md", table.concat(md, "\n"))
  return true
end

local list = assert(io.popen('find examples -name "*.lua" | sort'))
local n, failed = 0, 0
for file in list:lines() do
  local page, name = file:match("^examples/([^/]+)/([^/]+)%.lua$")
  if page and selected(file) then
    os.execute('mkdir -p "_gen/' .. page .. '" "_data/' .. page .. '"')
    local ok, err = run(file, page, name)
    n = n + 1
    if not ok then
      failed = failed + 1
      io.stderr:write("FAIL ", file, "\n", tostring(err), "\n")
    end
  end
end
list:close()

-- the dashboard scripts of ../examples, code only: _gen/scripts/<name>.md
os.execute('mkdir -p _gen/scripts')
local scripts = assert(io.popen('find ../examples -name "*.lua" | sort'))
for file in scripts:lines() do
  local name = file:match("([^/]+)%.lua$")
  local src = assert(io.open(file)):read("a"):gsub("%s+$", "")
  write("_gen/scripts/" .. name .. ".md", "```lua\n" .. src .. "\n```\n")
end
scripts:close()
print(string.format("%d examples, %d failed", n, failed))
os.exit(failed == 0 and 0 or 1)
