#!/bin/sh
# Builds the PDF. Needs LaTeX.
set -e
cd "$(dirname "$0")"
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error free-choice.tex > build.log; done
grep -ai "overfull\|undefined" build.log || true
mv free-choice.pdf free-choice-costs-half.pdf
rm -f free-choice.aux free-choice.out build.log free-choice.log
