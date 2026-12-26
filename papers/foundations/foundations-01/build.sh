#!/bin/sh
# Builds the figure and the PDF. Needs Python 3 with NumPy and Matplotlib, and LaTeX.
set -e
cd "$(dirname "$0")"
python3 plots.py
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error conspiracy.tex > build.log; done
grep -i "overfull\|undefined" build.log || true
mv conspiracy.pdf the-price-of-a-conspiracy.pdf
rm -f conspiracy.aux conspiracy.out build.log conspiracy.log
