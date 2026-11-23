#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <manifest.tsv> <out.fa> [threads]" >&2
    exit 1
fi

MANIFEST="$1"
OUT_FA="$2"
THREADS="${3:-8}"

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$DIR/bin/strata_asm"

if [ ! -x "$BIN" ]; then
    "$DIR/build.sh"
fi

OUT_DIR="$(dirname "$OUT_FA")"
if [ -n "$OUT_DIR" ] && [ "$OUT_DIR" != "." ]; then
    mkdir -p "$OUT_DIR"
fi

# Intermediate scratch dir lives under current working directory (never /tmp)
WORK_TMP="./strata_tmp_$$"
mkdir -p "$WORK_TMP"
trap 'rm -rf "$WORK_TMP"' EXIT

"$BIN" --manifest "$MANIFEST" --out "$OUT_FA" --threads "$THREADS" --tmp "$WORK_TMP"
