#!/bin/bash
# full cover of [0,1]x[0,1]: 256 strips in s, 2 processes
cd "$(dirname "$0")"; mkdir -p ${1:-out}; seq 0 255 | xargs -P2 -I{} bash -c './prove {} $(({}+1)) 256 22 '${1:-out}'/leaf_{}.txt > '${1:-out}'/log_{}.txt'
