#!/usr/bin/env bash
# Run from any directory with TeX Live, latexmk and the packages in style.tex.
set -eu
cd "$(dirname "$0")"
dest="$(mktemp -d)"
trap 'rm -rf "$dest"' EXIT
export SOURCE_DATE_EPOCH=1798534800
export FORCE_SOURCE_DATE=1
latexmk -pdf -interaction=nonstopmode -halt-on-error \
    -jobname=finite-modular-dilation -outdir="$dest" manuscript.tex
if grep -q 'Overfull' "$dest/finite-modular-dilation.log"; then
    echo "Check overfull boxes before copying the PDF." >&2
    exit 1
fi
cp "$dest/finite-modular-dilation.pdf" .
