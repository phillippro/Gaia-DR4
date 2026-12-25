"""Make an offline, editable LaTeX project from a completed draft build."""
from hashlib import sha256
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

PAPER = Path(__file__).resolve().parents[1]
OUT = PAPER/"output/HAT-P-7-LaTeX.zip"
URL = "https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip"
DIGEST = "008ed27b62a3b1689a256a53893df05080cd01b754b206f4833f864cb16fc25f"
NOTE = """HAT-P-7   |   Editable manuscript for scientific review

Select manuscript.tex as the main file and compile with pdfLaTeX at least twice.
A full TeX Live installation is recommended. The source uses AASTeX 7.0.2.
All tables and figure files are included. No local absolute paths are needed.

Edit the prose under sections/. The bibliography in references-ready.tex has
already been generated from references.bib. Remove references-ready.tex to
switch back to live BibTeX after changing references. The complete repository
build corrects a possible spurious single-year suffix in the official style.

The placeholder byline is intentional. Confirm authorship, data rights,
interpretation, references and the AI statement before external submission.
For the pilot assumptions, the archived simulations and the analysis see
https://github.com/phillippro/Gaia-DR4/tree/main/hat-p-7/paper

The unmodified class and style are provided for convenience under their
original terms. The full AAS distribution is included in vendor/ as received.
The AAS example files are independent of this research project.
Source distribution
""" + URL + "\nSHA-256 " + DIGEST + "\n"


def collect():
    bundle = PAPER/"work/aastex/aastex702.zip"
    if not bundle.exists() or sha256(bundle.read_bytes()).hexdigest() != DIGEST:
        sys.exit("First run sh build.sh --fetch with the pinned official archive.")
    files = {"START.txt": NOTE.encode(), "vendor/aastex702.zip": bundle.read_bytes()}
    with ZipFile(bundle) as z:
        for name in ("aastex702.cls", "aasjournalv7.1.bst"):
            files[name] = z.read(name)
    bbl = PAPER/"tmp/tex/manuscript.bbl"
    if not bbl.is_file() or bbl.stat().st_mtime_ns < (PAPER/"references.bib").stat().st_mtime_ns:
        sys.exit("Please rebuild the manuscript to update the bibliography.")
    files["references-ready.tex"] = bbl.read_bytes()
    files["references.bib"] = (PAPER/"references.bib").read_bytes()
    for pattern in ("generated/*.tex", "sections/*.tex", "figures/*.pdf"):
        for f in sorted(PAPER.glob(pattern)):
            files[str(f.relative_to(PAPER))] = f.read_bytes()
    src = (PAPER/"manuscript.tex").read_text(encoding="utf-8")
    bib = "\\bibliography{references}\n\\bibliographystyle{aasjournalv7.1}"
    if src.count(bib) != 1:
        sys.exit("Update the archive builder for the new bibliography setup.")
    ready = "\\IfFileExists{references-ready.tex}{\\input{references-ready.tex}}{%\n" + bib + "\n}"
    src = src.replace(bib, ready).replace(
        "% Build from this directory with sh build.sh. See README.md for dependencies.",
        "% Standalone version. See START.txt. Remove references-ready.tex to enable BibTeX.")
    files["manuscript.tex"] = src.encode()
    return files


def main():
    files = collect()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(OUT, "w") as z:
        for name, raw in sorted(files.items()):
            info = ZipInfo(name, (2026,12,25,0,0,0))
            info.external_attr = 0o100644 << 16
            z.writestr(info, raw, compress_type=ZIP_DEFLATED, compresslevel=8)
    with ZipFile(OUT) as z:
        if z.testzip() or any(z.read(k) != v for k,v in files.items()):
            sys.exit("Archive verification failed.")
    signature = sha256(OUT.read_bytes()).hexdigest()
    OUT.with_suffix(".zip.sha256").write_text(signature+"  "+OUT.name+"\n")
    print(f"{OUT.name} contains {len(files)} files. SHA-256 {signature}")


if __name__ == "__main__":
    main()
