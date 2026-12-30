"""Build the Letter from the exact contents of the TeX archive.

Run python3 build.py to rebuild the paper. See README.md for numerical verification.
This step uses no network or data files.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import shutil
import subprocess
import zipfile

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
    yield Path("authors.tex")
    yield Path("aastex702.cls")
    tex = (SRC / "Letter.tex").read_text(encoding="utf-8")
    for filename in dict.fromkeys(re.findall(r"\\includegraphics(?:\[.*?\])?\{([^}]+)\}", tex)):
        path = Path(filename)
        if path.is_absolute() or ".." in path.parts or not (SRC / path).is_file():
            raise ValueError("Missing or non-local figure " + filename)
        yield path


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
        products = {
            PDF / "Letter.pdf": compile_pdf(stage / "letter", "Letter"),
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
