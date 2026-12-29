#!/usr/bin/env bash
# Tectonic with its standard bundle, or TeX Live with latexmk.
set -eu
cd "$(dirname "$0")"
dest="$(mktemp -d)"
trap 'rm -rf "$dest"' EXIT
export SOURCE_DATE_EPOCH=1798534800
export FORCE_SOURCE_DATE=1
if command -v tectonic >/dev/null; then
    tectonic --keep-logs -k --outdir "$dest" manuscript.tex
else
    latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir="$dest" manuscript.tex
fi
if grep -q 'Overfull' "$dest/manuscript.log"; then
    grep 'Overfull' "$dest/manuscript.log"
    exit 1
fi
cp "$dest/manuscript.pdf" finite-interval-access.pdf
