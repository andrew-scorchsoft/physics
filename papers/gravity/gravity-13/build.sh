#!/bin/sh
# Builds the PDF. Needs LaTeX. The figure is made by explorations/named-problems/final-checks/numerics/figure.py.
set -e
cd "$(dirname "$0")"
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error noise.tex > build.log; done
grep -ai "overfull\|undefined" build.log || true
mv noise.pdf why-noise-blows-up.pdf
rm -f noise.aux noise.out build.log noise.log
