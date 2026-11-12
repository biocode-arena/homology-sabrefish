#!/bin/sh
# Build Sabrefish.  Runs in the copied search/ directory; output stays here.
set -e
cd "$(dirname "$0")"
CXX=${CXX:-g++}
mkdir -p bin
$CXX -std=c++17 -O3 -msse4.2 -mpopcnt -funroll-loops -fno-math-errno \
     -pthread -o bin/sabrefish src/main.cpp
echo "built bin/sabrefish"
