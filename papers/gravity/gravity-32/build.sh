#!/bin/sh
# Builds the PDF. Needs pdfLaTeX, and Python with matplotlib and scipy for the figures.
set -e
cd "$(dirname "$0")"
python3 plots.py
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex > build.log; done
grep -ai "overfull\|undefined" build.log || true
mv manuscript.pdf how-much-charge-keeps-a-driven-universe-smooth.pdf
rm -f manuscript.aux manuscript.out manuscript.log build.log
