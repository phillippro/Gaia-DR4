#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C
# Respect installed classes unless a pinned local copy was requested.
cache=../work/aastex
if [ "$#" -gt 0 ]; then
    if [ "$#" -ne 1 ] || [ "$1" != "--fetch" ]; then
        echo 'Usage: sh paper/build.sh [--fetch]' >&2
        exit 2
    fi
    mkdir -p "$cache"
    if [ ! -f "$cache/aastex702.zip" ]; then
        curl -fsSL --retry 2 https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip \
            -o "$cache/aastex702.zip"
    fi
    python3 - "$cache" <<'PY'
import hashlib
from pathlib import Path
import sys
import zipfile

folder = Path(sys.argv[1])
archive = folder / "aastex702.zip"
expected = "008ed27b62a3b1689a256a53893df05080cd01b754b206f4833f864cb16fc25f"
if hashlib.sha256(archive.read_bytes()).hexdigest() != expected:
    raise SystemExit(f"Changed AASTeX archive. Inspect {archive} before use.")
with zipfile.ZipFile(archive) as zipped:
    for name in ("aastex702.cls", "aasjournalv7.1.bst"):
        (folder / name).write_bytes(zipped.read(name))
PY
fi
if [ -d "$cache" ]; then
    export TEXINPUTS="$cache:${TEXINPUTS:-}"
    export BSTINPUTS="$cache:${BSTINPUTS:-}"
fi
if ! kpsewhich aastex702.cls >/dev/null || ! kpsewhich aasjournalv7.1.bst >/dev/null; then
    echo 'Missing AASTeX files. Use sh paper/build.sh --fetch or install AASTeX 7.0.2.' >&2
    exit 1
fi
pdflatex -interaction=nonstopmode -halt-on-error letter.tex > pass1.log || { tail -24 pass1.log; exit 1; }
bibtex letter > bibliography.log || { tail -35 bibliography.log; exit 1; }
# In this bibliography bst 7.1 gives the only Liu 2026 work an orphan
# year suffix. Skip the correction should any other suffix enter the file.
if [ "$(grep -cF '{\natexlab{' letter.bbl || true)" -eq 2 ] &&
    [ "$(grep -cF '2026{\natexlab{a}}' letter.bbl || true)" -eq 2 ] &&
    grep -Fq 'Y. Liu {et~al.}(2026{\natexlab{a}})' letter.bbl; then
    sed 's/2026{\\natexlab{a}}/2026/g' letter.bbl > letter.tmp
    mv letter.tmp letter.bbl
fi
for pass in 2 3 4; do
    pdflatex -interaction=nonstopmode -halt-on-error letter.tex > "pass$pass.log" || { tail -24 "pass$pass.log"; exit 1; }
done
if grep -iE 'undefined (citations|references)|citation .* undefined|reference .* undefined|multiply defined|LaTeX Error|^!' letter.log; then exit 1; fi
grep -E 'Overfull|Warning--|Output written' letter.log letter.blg || true
cp letter.pdf ../HD4113_Letter.pdf
