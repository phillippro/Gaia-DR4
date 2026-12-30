#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p tmp/pdfs/build output/pdf
cd source
src="$PWD"
dest=../tmp/pdfs/build
job=obliquity
input=$job.tex
if [ "$#" -gt 0 ] && [ "$1" = preview ]; then
  job=preview
  python3 -B - <<'PY'
import re,pathlib
P=pathlib.Path
def flatten(body):
    rx=r'\\input\{([A-Za-z_]+)\}'
    def replace(m):
        f=P(m[1]+'.tex')
        if not f.exists():
            print('Omitted in draft:',m[1])
            return ''
        return '\n'+flatten(f.read_text())+'\n'
    return re.sub(rx,replace,body)
def fig(m):
    graphics=re.findall(r'\\includegraphics.*?\{([A-Za-z_.]+)\}',m[0])
    if any(not P('../figures',v).exists() for v in graphics):return ''
    return m[0]
body=flatten(P("obliquity.tex").read_text())
body=re.sub(r'\\begin\{figure\*\}.*?\\end\{figure\*\}',fig,body,flags=re.S)
P('../tmp/pdfs/build/preview.tex').write_text(body)

PY
  input=$dest/$job.tex
fi
run_tex(){
  pdflatex -no-shell-escape -interaction=nonstopmode -file-line-error -halt-on-error -output-directory="$dest" "$input" >"$dest/$job.transcript" 2>&1 ||
    { tail -28 "$dest/$job.transcript"; exit 1; }
}
run_tex
(cd "$dest" && BIBINPUTS="$src:" BSTINPUTS="$src:" bibtex "$job")
run_tex
run_tex
for repeat in 1 2 3; do
  if ! grep -Eq 'Label\(s\) may have changed|Rerun to get cross-references right' "$dest/$job.log"; then break; fi
  run_tex
done
if [ "$job" = obliquity ];then
  if grep -E 'undefined references|undefined citations|Label\(s\) may have changed|Overfull|Missing character' "$dest/$job.log"; then
      echo "Inspect $dest/$job.log before distributing the article." >&2
      exit 1
  fi
  cp -p "$dest/$job.pdf" ../output/pdf/Gaia_DR4_Obliquity.pdf
fi
grep -E 'Warning|Overfull|Output written' "$dest/$job.log" |tail -24 || true
