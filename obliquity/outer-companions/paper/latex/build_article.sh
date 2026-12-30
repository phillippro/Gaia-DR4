#!/bin/sh
# Usage: sh build_article.sh [review]
set -eu
cd "$(dirname "$0")"
case "$#" in
  0) variant=read ;;
  1) variant=$1 ;;
  *) echo "Usage: sh build_article.sh [review]" >&2; exit 2 ;;
esac
case "$variant" in
  read) input=obliquity.tex; suffix= ;;
  review) input='\def\AJreferee{1}\input{obliquity.tex}'; suffix=_review ;;
  *) echo "Usage: sh build_article.sh [review]" >&2; exit 2 ;;
esac
mkdir -p "tmp/pdfs/$variant" output/pdf
cd source
src=$PWD
dest="../tmp/pdfs/$variant"
job=obliquity
# Use the BibTeX output in this build, even when a precompiled .bbl is present.
export TEXINPUTS="$dest:${TEXINPUTS:-}:"
export SOURCE_DATE_EPOCH=1798588800
export FORCE_SOURCE_DATE=1
run_tex(){
  pdflatex -no-shell-escape -interaction=nonstopmode -file-line-error \
    -halt-on-error -jobname="$job" -output-directory="$dest" "$input" \
    >"$dest/$job.transcript" 2>&1 || { tail -32 "$dest/$job.transcript"; exit 1; }
}
run_tex
(cd "$dest" && BIBINPUTS="$src:" BSTINPUTS="$src:" bibtex "$job")
run_tex
run_tex
for pass in 1 2 3 4; do
  if ! grep -Eq 'Label\(s\) may have changed|Rerun to get cross-references right|rerun LaTeX' "$dest/$job.log"; then break; fi
  run_tex
done
if grep -Ei 'undefined (references|citations)|Label\(s\) may have changed|Overfull|Missing character|multiply defined|LaTeX Warning: (Citation|Reference)' "$dest/$job.log"; then
  echo "Please inspect $dest/$job.log before distributing." >&2
  exit 1
fi
cp "$dest/$job.pdf" "../output/pdf/Gaia_DR4_Obliquity$suffix.pdf"
grep -E 'Warning|Output written' "$dest/$job.log" |tail -12 || true
