#!/bin/sh
# needs numpy, scipy, sympy; about 10 s
cd "$(dirname "$0")"; for f in algebra flux yoyo massive; do python3 $f.py > $f.out & done; wait
