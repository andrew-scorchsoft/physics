#!/bin/sh
# Builds the PDF. Needs LaTeX.
set -e
cd "$(dirname "$0")"
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex > build.log; done
grep -ai "overfull\|undefined" build.log || true
mv manuscript.pdf does-a-massless-graviton-rescue-a-massive-one.pdf
rm -f manuscript.aux manuscript.out manuscript.log build.log
