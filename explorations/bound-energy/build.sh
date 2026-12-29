#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for pass in 1 2; do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$out" persistent.tex
done
cp "$out/persistent.pdf" .
