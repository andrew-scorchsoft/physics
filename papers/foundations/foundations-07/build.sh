#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d .build-XXXXXXXX)
trap 'rm -rf "$out"' EXIT
export SOURCE_DATE_EPOCH=1798416000
cp style.tex paths.tex diagram.py "$out/"
(
  cd "$out"
  python diagram.py
  # Some minimal Debian images ship the TeX sources without a format or file index.
  if ! kpsewhich -engine=pdftex pdflatex.fmt >/dev/null && [ -d /usr/share/texlive/texmf-dist ]; then
    export TEXMF='{/usr/share/texmf,/usr/share/texlive/texmf-dist}'
    export TEXFORMATS=.: TEXFONTMAPS=.:
    pdftex -ini -etex -jobname=pdflatex -progname=pdflatex -interaction=nonstopmode -halt-on-error pdflatex.ini >format.log
    for map in lm cm symbols pdftex35; do cat "$(kpsewhich "$map.map")"; done >pdftex.map
  fi
  for pass in 1 2; do
    pdflatex -interaction=nonstopmode -halt-on-error paths.tex >build.log || { tail -40 build.log; exit 1; }
  done
  grep -Ei 'overfull|undefined|LaTeX Warning|Output written' build.log || :
)
cp "$out/paths.pdf" .
