#!/bin/sh
set -eu
cd "$(dirname "$0")"
if command -v tectonic >/dev/null 2>&1; then
    tectonic --only-cached counter.tex
else
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error counter.tex
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error counter.tex
fi
