#!/bin/bash
# Blind, independently written check of the D502 algebra and responses (about three minutes). run.py writes res.pkl, a cache for the others.
set -e
cd "$(dirname "$0")"
for s in run.py run2.py test_resp.py offshell.py ambig.py mc.py; do echo "== $s"; python3 -B $s; done
rm -f res.pkl
echo ALL PASS
