// siglua_run file.lua [args...]: runs a Lua script with the standard
// libraries and the global `sig`, registered as the MADS dashboard does.
extern "C" {
#include <lauxlib.h>
#include <lua.h>
#include <lualib.h>
}
#include "siglua/siglua.h"

#include <cstdio>

int main(int argc, char **argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: %s file.lua\n", argv[0]);
    return 2;
  }
  lua_State *L = luaL_newstate();
  luaL_openlibs(L);
  luaL_requiref(L, "sig", luaopen_siglua, 1);
  lua_pop(L, 1);
  lua_newtable(L); // arg, as the stock interpreter
  for (int i = 1; i < argc; ++i) {
    lua_pushstring(L, argv[i]);
    lua_rawseti(L, -2, i - 1);
  }
  lua_setglobal(L, "arg");
  const int rc = luaL_dofile(L, argv[1]);
  if (rc != LUA_OK)
    std::fprintf(stderr, "%s\n", lua_tostring(L, -1));
  lua_close(L);
  return rc == LUA_OK ? 0 : 1;
}
