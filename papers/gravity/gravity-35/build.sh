#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for pass in 1 2 3; do
  pdflatex -output-directory="$out" -interaction=nonstopmode -halt-on-error manuscript.tex >"$out/build.log" || { tail -40 "$out/build.log"; exit 1; }
done
grep -iE 'overfull|undefined|LaTeX Warning' "$out/build.log" || :
cp "$out/manuscript.pdf" energy-cost-of-a-field-receiver.pdf
