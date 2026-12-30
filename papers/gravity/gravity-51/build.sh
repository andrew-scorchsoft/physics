#!/bin/sh
# Requires pdfLaTeX, Latin Modern and TikZ. Keep auxiliary files out of the source tree.
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -output-directory="$tmp" -interaction=nonstopmode -halt-on-error manuscript.tex > "$tmp/build.log" || { tail -50 "$tmp/build.log"; exit 1; }
done
grep -Ei 'overfull|undefined|Warning' "$tmp/build.log" || true
cp "$tmp/manuscript.pdf" coulomb-correlation-for-separated-grains.pdf
