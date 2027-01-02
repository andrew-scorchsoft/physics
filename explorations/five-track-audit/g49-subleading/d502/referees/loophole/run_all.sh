#!/bin/sh
set -e
cd "$(dirname "$0")"
for f in A C cone ext cls cls2 cls3 rate spec triv; do echo "== $f"; python -B $f.py; done
echo ALL PASS
