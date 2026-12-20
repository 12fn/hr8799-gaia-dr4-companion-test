#!/bin/bash
set -eu
export TMPDIR="$PWD"
g++ -std=c++17 -shared -fPIC -O3 -fno-math-errno -o profile_new.so profile.cpp
mv profile_new.so profile.so
