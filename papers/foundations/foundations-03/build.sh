#!/bin/sh
set -eu
cd "$(dirname "$0")"
if command -v tectonic >/dev/null 2>&1; then
    tectonic shared-settings.tex
else
    pdflatex -interaction=nonstopmode -halt-on-error shared-settings.tex
    pdflatex -interaction=nonstopmode -halt-on-error shared-settings.tex
fi
