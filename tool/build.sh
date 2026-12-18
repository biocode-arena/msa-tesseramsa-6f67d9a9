#!/bin/sh
# TesseraMSA build: compiles the C++ sources into ./tessera
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "$DIR" || exit 1
CXX=${CXX:-g++}
FLAGS="-O3 -std=c++17 -fopenmp -funroll-loops"
ok=0
for arch in "-march=x86-64-v2 -mtune=generic" "" ; do
  if $CXX $FLAGS $arch -o tessera src/*.cpp 2>build.log; then
    ok=1
    echo "built tessera with: $FLAGS $arch"
    break
  fi
done
if [ "$ok" != 1 ]; then
  echo "build failed:" >&2
  cat build.log >&2
  exit 1
fi
exit 0
