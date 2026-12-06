#!/bin/sh
# Build qgen and the brute-force checker (Linux, macOS with g++, or MSYS2/MinGW).
set -e
g++ -O3 -march=native -std=c++17 -pthread qgen.cpp -o qgen
g++ -O3 -march=native -std=c++17 bf.cpp -o bf
./qgen selftest
