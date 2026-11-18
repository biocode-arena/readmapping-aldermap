#!/bin/sh
set -eu
cd "$(dirname "$0")"
binary=$(mktemp .aldermap.XXXXXX)
trap 'rm -f "$binary"' EXIT
"${CXX:-g++}" -std=c++17 -O3 -march=native -DNDEBUG -fopenmp mapper.cpp -o "$binary" -Wl,-l:libz.so.1
chmod 755 "$binary"
mv -f "$binary" aldermap
