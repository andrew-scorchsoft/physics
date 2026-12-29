#!/bin/sh
# Run with a standard TeX Live installation. Keep temporary files outside the tree.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for paper in clock halo plane; do
    for pass in 1 2; do
        pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$out" "$paper.tex"
    done
    cp "$out/$paper.pdf" "$paper.pdf"
done
