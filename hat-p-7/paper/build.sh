#!/bin/sh
# From any directory. No Slurm, no simulator runs, no network without --fetch.
set -eu
cd "$(dirname "$0")"
fetch=0
figures=0
guide=0
for arg in "$@"; do
    case "$arg" in
        --fetch) fetch=1 ;;
        --figures) figures=1 ;;
        --guide) guide=1 ;;
        *) echo 'Usage: sh build.sh [--fetch] [--figures] [--guide]' >&2; exit 2 ;;
    esac
done
python3 analysis/products.py
if [ "$figures" = 1 ]; then python3 analysis/figures.py; fi
mkdir -p work/aastex tmp/tex output/pdf
archive=work/aastex/aastex702.zip
if [ "$fetch" = 1 ] && [ ! -f "$archive" ]; then
    curl -fsSL https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip -o "$archive.part"
    mv "$archive.part" "$archive"
fi
# Use only the two required files from the official archive, pinned by hash.
if [ -f "$archive" ]; then
    python3 - "$archive" <<'PY'
import hashlib, pathlib, sys, zipfile
p = pathlib.Path(sys.argv[1])
if hashlib.sha256(p.read_bytes()).hexdigest() != '008ed27b62a3b1689a256a53893df05080cd01b754b206f4833f864cb16fc25f':
    raise SystemExit("AASTeX archive checksum changed. Check the version and source before using it.")
with zipfile.ZipFile(p) as z:
    for name in ("aastex702.cls", "aasjournalv7.1.bst"):
        (p.parent / name).write_bytes(z.read(name))
PY
fi
export TEXINPUTS=".:$PWD/work/aastex:${TEXINPUTS:-}"
export BIBINPUTS="$PWD:${BIBINPUTS:-}"
export BSTINPUTS="$PWD/work/aastex:${BSTINPUTS:-}"
export SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-1798156800}" FORCE_SOURCE_DATE=1
for name in aastex702.cls aasjournalv7.1.bst; do
    if ! kpsewhich "$name" >/dev/null; then
        echo "Missing $name. Run sh build.sh --fetch or install AASTeX 7.0.2." >&2
        exit 1
    fi
done
run_tex() {
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode \
        -file-line-error -output-directory=tmp/tex manuscript.tex >"tmp/tex/$1.log" ||
        { tail -40 "tmp/tex/$1.log" >&2; exit 1; }
}
run_tex pass1
(cd tmp/tex && bibtex manuscript)
python3 analysis/labels.py tmp/tex/manuscript.bbl
run_tex pass2
run_tex pass3
run_tex pass4
if grep -E 'undefined (references|citations)|Citation .* undefined|Reference .* undefined|multiply defined|Rerun to get cross-references right' tmp/tex/manuscript.log; then
    echo 'Resolve citations and labels before release.' >&2
    exit 1
fi
cp tmp/tex/manuscript.pdf output/pdf/HAT-P-7-draft.pdf
if [ "$guide" = 1 ]; then python3 analysis/guide.py; fi
grep 'Output written' tmp/tex/manuscript.log
echo "Draft built in $PWD/output/pdf/"
