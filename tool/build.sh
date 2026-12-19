#!/usr/bin/env bash
# Build Ortholoom from source. The binary is written to build/ inside this directory.
# Compilers are tried in order ($CXX if set, the toolchain prefix g++, g++, c++,
# clang++); the first one that compiles the source is used. libstdc++ and libgcc
# are linked statically so the binary does not depend on LD_LIBRARY_PATH at run time.
set -uo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$DIR/build"
CANDIDATES=()
if [ -n "${CXX:-}" ]; then CANDIDATES+=("$CXX"); fi
CANDIDATES+=(/opt/nbb-agent-env/bin/g++ g++ c++ clang++)
for c in "${CANDIDATES[@]}"; do
  command -v "$c" >/dev/null 2>&1 || continue
  # Baseline x86-64 code; the AVX2 alignment kernel is selected at run time.
  for extra in "-static-libstdc++ -static-libgcc" ""; do
    # shellcheck disable=SC2086
    if "$c" -O3 -std=c++17 -pthread $extra -o "$DIR/build/ortholoom.tmp" "$DIR/src/ortholoom.cpp" \
        2>"$DIR/build/compile.log"; then
      mv -f "$DIR/build/ortholoom.tmp" "$DIR/build/ortholoom"
      echo "built $DIR/build/ortholoom with $c $extra"
      exit 0
    fi
  done
done
echo "build.sh: compilation failed with all candidate compilers; last log:" >&2
cat "$DIR/build/compile.log" >&2
exit 1
