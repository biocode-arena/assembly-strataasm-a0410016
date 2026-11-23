#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$DIR/bin"

g++ -O3 -std=c++20 -pthread -Wall -Wextra -Wno-unused-parameter -Wno-unused-function \
    -I"$DIR/src" \
    "$DIR/src/main.cpp" \
    -o "$DIR/bin/strata_asm"
