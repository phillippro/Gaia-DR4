"""Build the Letter from the exact contents of the TeX archive.

Run python3 build.py to rebuild the paper. See README.md for numerical verification.
The build uses the TeX sources, vector figures and PyMuPDF, entirely offline.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import shutil
import subprocess
import zipfile

import fitz

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "source"
OUT = ROOT / "output"
PDF = OUT / "pdf"
BUNDLE = "Letter_TeX.zip"


def compile_pdf(work, main):
    command = [
        "pdflatex",
        "-no-shell-escape",
        "-file-line-error",
        "-interaction=nonstopmode",
        "-halt-on-error",
        main + ".tex",
    ]
    for _ in range(3):
        result = subprocess.run(
            command,
            cwd=work,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
        )
        if result.returncode:
            raise SystemExit("\n".join(result.stdout.splitlines()[-28:]))
    log = (work / (main + ".log")).read_text(errors="replace")
    flagged = [
        s.strip()
        for s in log.splitlines()
        if re.search(
            r"undefined (references|citations)|multiply defined|Rerun to get|missing character|"
            r"duplicate ignored|Overfull \\[hv]box|LaTeX Warning|Package .* Warning",
            s,
            re.I,
        )
    ]
    (ROOT / "checks").mkdir(exist_ok=True)
    (ROOT / "checks/letter_pass3.log").write_text(log)
    if flagged:
        print("Check the final pass of", main, *flagged, sep="\n")
    if re.search(
        r"undefined (references|citations)|multiply defined|missing character", log, re.I
    ):
        raise SystemExit("Unresolved references or missing glyphs")
    match = re.search(r"Output written on .+? \((\d+) page", log, re.S)
    print(
        "Built",
        main,
        "in three passes,",
        match.group(1) if match else "unknown",
        "pages,",
        len(flagged),
        "flagged log lines",
    )
    return work / (main + ".pdf")


def letter_files():
    yield Path("Letter.tex")
    yield Path("Appendices.tex")
    yield Path("authors.tex")
    yield Path("aastex702.cls")
    tex = (SRC / "Letter.tex").read_text(encoding="utf-8")
    for filename in dict.fromkeys(re.findall(r"\\includegraphics(?:\[.*?\])?\{([^}]+)\}", tex)):
        path = Path(filename)
        if path.is_absolute() or ".." in path.parts or not (SRC / path).is_file():
            raise ValueError("Missing or non-local figure " + filename)
        yield path


def reading_copy(manuscript, target):
    """Copy the printed appendices and references, remapping their hyperlinks."""
    public = ("https://github.com/phillippro/Gaia-DR4/blob/main/tau-ceti/"
              "apjl_followup/annual-orbits/output/pdf/Letter.pdf")
    with fitz.open(manuscript) as full, fitz.open() as out:
        entries = [row for row in full.get_toc(simple=False)
                   if row[3].get("nameddest", "").startswith("appendix.")]
        letters = [row[3]["nameddest"].split(".")[-1] for row in entries]
        if letters != list("ABCDE"):
            raise ValueError("Expected five appendix bookmarks")
        first = entries[0][2] - 1
        if not full[first].search_for("APPENDIX"):
            raise ValueError("Start the appendix on a new page")
        out.insert_pdf(full, from_page=first, links=False, annots=False, widgets=False)

        def destination(info):
            p = info["page"]
            # Named destinations in pdfTeX use PDF coordinates (origin at lower left).
            point = fitz.Point(info["to"])
            if info.get("nameddest"):
                point = point * full[p].transformation_matrix
            return dict(kind=fitz.LINK_GOTO, page=p-first, to=point, zoom=0)

        for j, page in enumerate(out):
            for link in full[first+j].get_links():
                if "uri" in link:
                    dest = dict(kind=fitz.LINK_URI, uri=link["uri"])
                elif link["page"] < first:
                    dest = dict(kind=fitz.LINK_URI, uri=public + "#page=" + str(link["page"]+1))
                else:
                    dest = destination(link)
                page.insert_link({"from": link["from"], **dest})
        toc = [[1, letter + ". " + title, page-first, destination(info)]
               for letter, (_, title, page, info) in zip(letters, entries)]
        for page in out:
            hits = page.search_for("REFERENCES")
            if hits:
                toc.append([1, "References", page.number+1, max(0.0, hits[0].y0-12)])
                break
        if len(toc) != 6:
            raise ValueError("References missing from reading copy")
        out.set_toc(toc)
        out.set_page_labels([dict(startpage=0, prefix="", style="D", firstpagenum=first+1)])
        out.set_metadata(dict(title="Appendices A–E | " + full.metadata["title"],
                              subject="Reading extract with original page numbers and references",
                              author=full.metadata.get("author") or ""))
        out.save(target, garbage=4, deflate=True)
        print("Extracted manuscript pages", first+1, "through", len(full))
    return target


def build():
    PDF.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory() as tmp:
        stage = Path(tmp)
        archive = stage / BUNDLE
        with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as out:
            for path in letter_files():
                out.write(SRC / path, path.as_posix())
        with zipfile.ZipFile(archive) as package:
            if package.testzip() is not None:
                raise SystemExit("Archive CRC check failed")
            package.extractall(stage / "letter")
        manuscript = compile_pdf(stage / "letter", "Letter")
        products = {
            PDF / "Letter.pdf": manuscript,
            PDF / "Appendices.pdf": reading_copy(manuscript, stage / "Appendices.pdf"),
            OUT / BUNDLE: archive,
        }
        for dest, result in products.items():
            temp = dest.with_suffix(dest.suffix + ".new")
            shutil.copyfile(result, temp)
            temp.replace(dest)
            print(dest.relative_to(ROOT))
    byline = (SRC / "authors.tex").read_text(encoding="utf-8")
    if not re.search(r"^\s*\\author\b", byline, re.M):
        print(
            "This research draft has no byline."
        )


if __name__ == "__main__":
    build()
