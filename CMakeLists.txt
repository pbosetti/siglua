cmake_minimum_required(VERSION 3.24)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR AND
   NOT DEFINED CMAKE_BUILD_TYPE AND NOT DEFINED CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build.")
endif()

project(siglua VERSION 0.1.0 LANGUAGES C CXX)

option(SIGLUA_BUILD_TESTS "Build tests and the siglua_run host" ${PROJECT_IS_TOP_LEVEL})
set(_module_default OFF)
if(PROJECT_IS_TOP_LEVEL AND NOT WIN32)
  set(_module_default ON)
endif()
option(SIGLUA_BUILD_MODULE "Build siglua.so for require() in a stock Lua 5.4" ${_module_default})
set(SIGLUA_LUA_TARGET "" CACHE STRING
    "Existing Lua 5.4 library target to bind to (e.g. dash_lua); empty: fetch Lua 5.4.7")

include(FetchContent)

# Core (C++20, no Lua) ########################################################
add_library(siglua STATIC
  src/core/time.cpp src/core/stats.cpp src/core/filters.cpp
  src/core/spectral.cpp src/core/events.cpp)
target_include_directories(siglua PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(siglua PUBLIC cxx_std_20)
set_target_properties(siglua PROPERTIES POSITION_INDEPENDENT_CODE ON)
if(MSVC)
  target_compile_options(siglua PRIVATE /W4)
else()
  target_compile_options(siglua PRIVATE -Wall -Wextra -Wpedantic)
endif()

# Lua ##########################################################################
if(NOT SIGLUA_LUA_TARGET)
  FetchContent_Declare(siglua_lua
    SOURCE_SUBDIR _no_cmake # populate only
    GIT_REPOSITORY https://github.com/lua/lua.git
    GIT_TAG v5.4.7
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(siglua_lua)
  file(GLOB _lua_sources ${siglua_lua_SOURCE_DIR}/*.c)
  list(FILTER _lua_sources EXCLUDE REGEX "/(lua|luac|onelua|ltests)\\.c$")
  add_library(siglua_liblua STATIC ${_lua_sources})
  set_target_properties(siglua_liblua PROPERTIES LINKER_LANGUAGE C
                        POSITION_INDEPENDENT_CODE ON)
  target_include_directories(siglua_liblua SYSTEM PUBLIC ${siglua_lua_SOURCE_DIR})
  if(APPLE)
    target_compile_definitions(siglua_liblua PRIVATE LUA_USE_MACOSX)
  elseif(UNIX)
    target_compile_definitions(siglua_liblua PRIVATE LUA_USE_LINUX)
    target_link_libraries(siglua_liblua PUBLIC m dl)
  endif()
  set(SIGLUA_LUA_TARGET siglua_liblua)
endif()

# Bindings: luaopen_siglua() ###################################################
add_library(siglua_lua STATIC src/lua/siglua_lua.cpp)
target_link_libraries(siglua_lua PUBLIC siglua ${SIGLUA_LUA_TARGET})

if(SIGLUA_BUILD_MODULE)
  # Lua symbols come from the host interpreter: headers only, no linking.
  add_library(siglua_module MODULE src/lua/siglua_lua.cpp)
  set_target_properties(siglua_module PROPERTIES OUTPUT_NAME siglua PREFIX ""
                        SUFFIX ".so")
  target_include_directories(siglua_module PRIVATE
    $<TARGET_PROPERTY:${SIGLUA_LUA_TARGET},INTERFACE_INCLUDE_DIRECTORIES>)
  target_link_libraries(siglua_module PRIVATE siglua)
  if(APPLE)
    target_link_options(siglua_module PRIVATE -undefined dynamic_lookup)
  endif()
endif()

# Tests ########################################################################
if(SIGLUA_BUILD_TESTS)
  enable_testing()
  FetchContent_Declare(siglua_doctest
    SOURCE_SUBDIR _no_cmake # header only; its CMake is too old for CMake 4
    GIT_REPOSITORY https://github.com/doctest/doctest.git
    GIT_TAG v2.4.11
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(siglua_doctest)

  add_executable(siglua_tests tests/test_core.cpp)
  target_link_libraries(siglua_tests PRIVATE siglua)
  target_include_directories(siglua_tests SYSTEM PRIVATE ${siglua_doctest_SOURCE_DIR})
  add_test(NAME core COMMAND siglua_tests)

  # siglua_run file.lua: standard libs + global `sig`, as in the dashboard
  add_executable(siglua_run tests/siglua_run.cpp)
  target_link_libraries(siglua_run PRIVATE siglua_lua)
  file(GLOB _lua_tests CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/lua/test_*.lua)
  foreach(_t ${_lua_tests})
    get_filename_component(_name ${_t} NAME_WE)
    add_test(NAME lua_${_name} COMMAND siglua_run ${_t})
  endforeach()

  # require "siglua" from a stock interpreter (only when Lua was fetched here)
  if(SIGLUA_BUILD_MODULE AND TARGET siglua_liblua)
    add_executable(siglua_lua_interp ${siglua_lua_SOURCE_DIR}/lua.c)
    target_link_libraries(siglua_lua_interp PRIVATE siglua_liblua)
    set_target_properties(siglua_lua_interp PROPERTIES ENABLE_EXPORTS ON
                          LINKER_LANGUAGE C)
    add_dependencies(siglua_lua_interp siglua_module)
    add_test(NAME lua_require COMMAND siglua_lua_interp -e
      "package.cpath='$<TARGET_FILE_DIR:siglua_module>/?.so' local s = require 'siglua' assert(s.stats():push(2) == 2) print('ok require')")
  endif()
endif()
