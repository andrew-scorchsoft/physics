#!/bin/sh
set -eu
cd "$(dirname "$0")"
if command -v tectonic >/dev/null 2>&1; then
    tectonic noisy-pauli.tex
else
    pdflatex -interaction=nonstopmode -halt-on-error noisy-pauli.tex
    pdflatex -interaction=nonstopmode -halt-on-error noisy-pauli.tex
fi
