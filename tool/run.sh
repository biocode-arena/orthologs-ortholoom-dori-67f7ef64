#!/bin/sh
# Ortholoom entry point.
# Usage: run.sh <proteomes.tar> <out.tsv> <threads>
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ "$#" -lt 2 ]; then
  echo "usage: run.sh <proteomes.tar> <out.tsv> <threads>" >&2
  exit 2
fi
THREADS="${3:-1}"
BIN="$DIR/build/ortholoom"
mkdir -p -- "$(dirname -- "$2")" 2>/dev/null || true
if [ ! -x "$BIN" ]; then
  bash "$DIR/build.sh" >&2
fi
exec "$BIN" "$1" "$2" "$THREADS"
