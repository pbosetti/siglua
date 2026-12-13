/* siglua Lua 5.4 bindings: luaopen_siglua returns the `sig` table.
   Embedding:  luaL_requiref(L, "sig", luaopen_siglua, 1); lua_pop(L, 1);
   Stock Lua:  local sig = require "siglua"   (siglua.so on package.cpath) */
#ifndef SIGLUA_H
#define SIGLUA_H

struct lua_State;

#ifdef __cplusplus
extern "C"
#endif
    int
    luaopen_siglua(struct lua_State *L);

#endif
