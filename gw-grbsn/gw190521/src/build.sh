#!/usr/bin/env bash
# Run three passes for each AASTeX proof. Source and science files are shared.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p output/pdf tmp/tex
cd manuscript
if [ "$#" = 0 ]; then set -- Gaia_GW190521 Gaia_GW190521_lines; fi
for name in "$@"; do
  case "$name" in
    Gaia_GW190521|Gaia_GW190521_lines) ;;
    *) exit 2 ;;
  esac
  dest="../tmp/tex/$name"
  mkdir -p "$dest"
  for pass in 1 2 3; do
    if ! pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -file-line-error \
        -output-directory="$dest" "$name.tex" >"$dest/pass$pass.txt" 2>&1; then
      tail -n 24 "$dest/pass$pass.txt"
      exit 1
    fi
  done
  grep -E 'Overfull|Citation.+undefined|Reference.+undefined|undefined (references|citations)|Output written' "$dest/$name.log" || true
  cp "$dest/$name.pdf" "../output/pdf/$name.pdf"
done
