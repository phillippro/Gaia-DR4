"""Pack the HD 41004 paper and a smaller standalone LaTeX archive.

Use the manuscript version and the derived data that are already present.
Checksums are regenerated, so check the supplied manifest before rebuilding.
"""
from pathlib import Path
import hashlib
import os
import re
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
DEST = ROOT / "output"
PDF = DEST / "pdf/HD41004_paper.pdf"
VIEWER = DEST / "HD41004_Gaia_DR4.html"
CONT = ROOT.parent / "continuation"
PREFIX = Path("Gaia-DR4/hd41004")
here = """# HD 41004 working article

Read [the article](paper/output/pdf/HD41004_paper.pdf) and the [publication plan](paper/README.md).
Inspect the [Gaia DR4 fit](paper/figures/gaia_fit.png) or open the [interactive viewer](paper/output/HD41004_Gaia_DR4.html) offline.
For verification, follow [REPRODUCE.md](paper/REPRODUCE.md) from the paper directory.
Run `shasum -a 256 -c SHA256SUMS` there and `sh run.sh verify` with the dependencies installed.
For the print file run `cd output/pdf` followed by `shasum -a 256 -c SHA256SUMS`.
The continuation directory holds just the required support files. The earlier
research project is available at [GitHub](https://github.com/phillippro/Gaia-DR4/tree/main/hd41004).
The full ZIP excludes the original observatory downloads and journal files.
The public URLs and file checksums are included.
"""
texnote = """HD 41004  /  Internal research draft, 24 December 2026

Compile manuscript.tex with pdflatex. Keep figures/ in the same directory.
The numbered references are included directly. Use references.bib to convert
to a journal bibliography. This is a portable article layout with space for
the authors to supply their own names and affiliations after scientific review.
See the full analysis package for the editable Markdown master, data sources,
analysis scripts and the publication plan.
"""
REQUIRED = """binary pairs rv_design gaia_windows hgca hip_scan forecast sky_plan
epoch_audit speckle holdouts cadence""".split()
SCRIPTS = """boundaries build_package calibration comparison convergence coupled diagnostics doppler
draft drift figure_audit figures injection lineage matched next_rv observations power predict
profiles reduce replacement selection spectroscopy stress test_paper test_results gaia_fit
scan_bias gaia_plots epoch_view blend_null blend_trials blend_diagnostics pair_transfer
orientation blend_signal angle_test frequency_control flag_controls resolved_check peak_test test_gaia_fit""".split()
DOCUMENTS = """.gitignore README.md REPRODUCE.md analysis_plan.txt manuscript.md manuscript.tex
references.bib requirements.txt run.sh sources.json pair_plan.txt validation_plan.txt
viewer.html.in check_viewer.js""".split()


def hash_file(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def check_references(folder):
    for f in folder.glob("*.md"):
        for link in re.findall(r"\]\(([^)]+)\)", f.read_text()):
            if link.startswith(("https://", "http://", "#")):
                continue
            if not (f.parent / link.split("#")[0]).exists():
                raise ValueError(f"Missing link in {f}: {link}")
    tex = (folder / "manuscript.tex").read_text()
    images = re.findall(r"\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}", tex)
    expected = {p.relative_to(folder).as_posix() for p in (folder / "figures").glob("*.png")}
    if set(images) != expected or len(images) != len(expected) or len(expected) != 15:
        raise ValueError("missing figure in article")
    if len(re.findall(r"^@", (folder / "references.bib").read_text(), re.M)) != 19:
        raise ValueError("review bibliography")


def pack(name, content):
    paths = list(content)
    if any(
        p.is_absolute() or set(p.parts) & {"..", "work", "tmp", "__pycache__", ".git"}
        for p in paths
    ):
        raise ValueError("unsafe archive member")
    archive = DEST / name
    with zipfile.ZipFile(archive, "w") as out:
        for path in sorted(paths):
            data = content[path]
            item = zipfile.ZipInfo(path.as_posix(), (2026, 12, 24, 0, 0, 0))
            item.create_system = 3
            item.external_attr = (0o100755 if path.suffix == ".sh" else 0o100644) << 16
            out.writestr(
                item,
                data.read_bytes() if isinstance(data, Path) else data.encode(),
                compress_type=zipfile.ZIP_DEFLATED,
                compresslevel=9,
            )
    with zipfile.ZipFile(archive) as z:
        if z.testzip() or len(set(z.namelist())) != len(paths):
            raise ValueError("corrupt archive")
        print(name, len(paths), archive.stat().st_size, hash_file(archive))
    return archive


def run():
    check_references(ROOT)
    doc = [ROOT / p for p in DOCUMENTS] + [ROOT / (s + ".py") for s in SCRIPTS]
    docs = [CONT / (s + ".py") for s in REQUIRED] + [CONT / "followup/speckle_sources.tsv"]
    results = [p for p in (ROOT / "data").iterdir() if p.suffix in (".json", ".tsv")]
    fig = sorted((ROOT / "figures").glob("*.png"))
    if len(fig) != 15 or not PDF.is_file() or not VIEWER.is_file():
        raise ValueError("render manuscript before bundling")
    listed = sorted(doc + docs + results + fig)
    if any(not p.is_file() or p.is_symlink() for p in listed):
        raise ValueError("check included files")
    manifest = ROOT / "SHA256SUMS"
    manifest.write_text("".join(f"{hash_file(p)}  {os.path.relpath(p,ROOT)}\n" for p in listed))
    print_manifest = PDF.parent / "SHA256SUMS"
    print_manifest.write_text(f"{hash_file(PDF)}  {PDF.name}\n")
    all_files = {PREFIX / "README.md": here}
    for p in listed + [manifest, PDF, print_manifest, VIEWER]:
        all_files[PREFIX / p.relative_to(ROOT.parent)] = p
    main = pack("HD41004_paper.zip", all_files)
    latex = {Path("README.txt"): texnote}
    for p in [ROOT / "manuscript.tex", ROOT / "references.bib", *fig]:
        latex[p.relative_to(ROOT)] = p
    small = pack("HD41004_latex.zip", latex)
    (DEST / "SHA256SUMS").write_text(
        "".join(f"{hash_file(p)}  {p.name}\n" for p in (main, small, VIEWER))
    )
    with tempfile.TemporaryDirectory(dir=DEST) as tmp:
        with zipfile.ZipFile(main) as z:
            z.extractall(tmp)
        check_references(Path(tmp) / PREFIX / "paper")
        for p in listed + [manifest, PDF, print_manifest, VIEWER]:
            copy = Path(tmp) / PREFIX / p.relative_to(ROOT.parent)
            if hash_file(copy) != hash_file(p):
                raise ValueError("copy mismatch")
    print(len(listed), "source checksums and all links verified")


if __name__ == "__main__":
    run()
