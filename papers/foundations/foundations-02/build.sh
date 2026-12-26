#!/bin/sh
# Builds the PDF. Needs LaTeX.
set -e
cd "$(dirname "$0")"
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error independent-settings.tex > build.log; done
grep -ai "overfull\|undefined" build.log || true
mv independent-settings.pdf independent-settings-cost-at-least-half.pdf
rm -f independent-settings.aux independent-settings.out build.log independent-settings.log
