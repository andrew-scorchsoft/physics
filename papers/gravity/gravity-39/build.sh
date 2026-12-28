#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d ./.tex-XXXXXX)
trap 'rm -rf "$out"' EXIT
export SOURCE_DATE_EPOCH=1798416000
# Minimal Debian images sometimes ship the TeX trees without generated indices.
if ! kpsewhich pdflatex.fmt >/dev/null && [ -d /usr/share/texlive/texmf-dist ]; then
  export TEXMF="{/usr/share/texlive/texmf-dist,/usr/share/texmf,/etc/texmf}"
  export TEXFORMATS="$PWD/$out:"
  export TEXFONTMAPS="$PWD/$out:"
  for m in cm cmextra symbols latxfont lm; do
    cat "$(kpsewhich "$m.map")" >> "$out/pdftex.map"
  done
  (cd "$out" && pdftex -ini -interaction=nonstopmode -halt-on-error -jobname=pdflatex -progname=pdflatex -etex pdflatex.ini > format.log)
fi
for pass in 1 2; do
  pdflatex -output-directory="$out" -interaction=nonstopmode -halt-on-error manuscript.tex >"$out/build.log" || { tail -40 "$out/build.log"; exit 1; }
done
grep -iE 'overfull|undefined|LaTeX Warning|pdfTeX warning' "$out/build.log" || :
cp "$out/manuscript.pdf" two-interval-lengths.pdf
