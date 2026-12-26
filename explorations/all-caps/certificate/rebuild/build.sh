#!/bin/bash
cd "$(dirname "$0")"; g++ ${SRC:-prove.cpp} $(build/bin/capd-config --cflags) -O2 -frounding-math -o ${OUT:-prove} $(build/bin/capd-config --libs)
