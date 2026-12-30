#!/bin/sh
set -eu
cd "$(dirname "$0")"
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex > build.log || { tail -40 build.log; exit 1; }
done
grep -iE 'overfull|undefined|warning' build.log || true
mv manuscript.pdf angular-moments-of-soft-forward-amplitudes.pdf
rm -f manuscript.aux manuscript.out manuscript.log build.log
