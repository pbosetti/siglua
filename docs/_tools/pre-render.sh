#!/bin/sh
# Quarto pre-render: runs the examples, regenerating _gen/ and _data/.
# SIGLUA_RUN overrides the path of the siglua_run host (default: ../build).
set -e
cd "$(dirname "$0")/.."
exec "${SIGLUA_RUN:-../build/siglua_run}" _tools/run_examples.lua
