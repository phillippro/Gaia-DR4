"""Bundle the offline analysis and a smaller read-only copy, with SHA-256 checks.

Write to a fresh output directory or a directory with no matching names.
Command line: python3 release.py /path/to/output
"""
import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import tempfile
from pathlib import Path
from urllib.parse import unquote, urlsplit
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parent
DATE = "2026-12-25"
STAMP = (2026, 12, 25, 0, 0, 0)
MANIFEST = "MANIFEST.sha256"
COMMON = {
    "README.md",
    "REPORT.html",
    "REPORT.md",
    "METHODS.md",
    "archive.csv",
    "environment.json",
    "requirements.txt",
    "replay_check.json",
}
TOP = COMMON | {".gitignore", "run.sh", "test_report.cjs", "report_layout.html"}
DIRECTORIES = {"raw", "results", "figures", "input", "queries"}


def digest(stream):
    h = hashlib.sha256()
    for chunk in iter(lambda: stream.read(2 ** 20), b""):
        h.update(chunk)
    return h.hexdigest()


def sha(path):
    with open(path, "rb") as f:
        return digest(f)


def inventory():
    full = set()
    for f in ROOT.iterdir():
        if f.name in DIRECTORIES:
            paths = f.rglob("*")
        elif f.name in TOP or f.suffix == ".py":
            paths = [f]
        else:
            continue
        for p in paths:
            if p.is_symlink():
                raise ValueError("Symlink outside snapshot contract " + str(p))
            if p.is_file() and p.name != ".DS_Store":
                full.add(p.relative_to(ROOT).as_posix())
    if not TOP <= full:
        raise ValueError("Missing release files " + str(TOP - full))
    small = COMMON | {k for k in full if k.split("/")[0] in {"results", "figures"}}
    for k in full:
        if k.startswith("input/") and Path(k).suffix in (".csv", ".dat", ".json"):
            small.add(k)
    soup = BeautifulSoup(Path("REPORT.html").read_text(), "html.parser")
    links = {a["href"] for a in soup.select("a[href]")}
    for k in ("REPORT.md", "METHODS.md", "README.md"):
        links.update(re.findall(r"\]\(([^\s)]+)\)", Path(k).read_text()))
    for link in links:
        x = urlsplit(link)
        if x.scheme or not x.path:
            continue
        small.add(unquote(x.path))
    with open("results/targets_plus.csv", newline="") as f:
        for row in csv.DictReader(f):
            small.add("results/" + row["details"])
    for k in ("companion_rvs", "imaging_positions", "primary_rvs", "gaia_transits", "mass_limits"):
        with open("results/" + k + ".csv", newline="") as f:
            for row in csv.DictReader(f):
                small.add(row["origin"])
    if not small <= full:
        raise ValueError("Missing dependencies " + str(small - full))
    return sorted(full), sorted(small)


def write_member(z, name, payload, executable=False):
    info = ZipInfo(name, STAMP)
    info.create_system = 3
    info.external_attr = (0o100755 if executable else 0o100644) << 16
    info.compress_type = ZIP_DEFLATED
    with z.open(info, "w") as dst:
        if isinstance(payload, bytes):
            dst.write(payload)
        else:
            with open(payload, "rb") as src:
                shutil.copyfileobj(src, dst, length=2 ** 20)


def check(archive, root):
    with ZipFile(archive) as z:
        names = z.namelist()
        if len(names) != len(set(names)):
            raise ValueError("Duplicate archive paths")
        manifest = z.read(root + MANIFEST).decode().splitlines()
        items = {name: key for key, name in (r.split("  ", 1) for r in manifest)}
        if len(items) != len(manifest) or set(names) != {root + k for k in items} | {
            root + MANIFEST
        }:
            raise ValueError("Archive does not match its manifest")
        for k, h in items.items():
            if Path(k).is_absolute() or ".." in Path(k).parts:
                raise ValueError(k)
            with z.open(root + k) as f:
                if digest(f) != h:
                    raise ValueError("Corrupt archive member " + k)
        return len(items)


def produce(dst, files, digests, root, read_only=False):
    extras = {}
    if read_only:
        extras["START-HERE.txt"] = (
            "Open REPORT.html in a browser. No network is required.\n"
            "Use Find a target to select components and export observations.\n"
            "See results/mass_limits.csv for period-specific bounds on nine hosts.\n"
            "Keep the data folders beside this page to open linked tables and figures.\n"
            "The data are also in results/companion_rvs.csv, results/imaging_positions.csv,\n"
            "results/primary_rvs.csv and results/gaia_transits.csv. Read IDs as text.\n"
            "For signs, offsets, units, time standards and overlap flags, see METHODS.md.\n\n"
            "This is the reading edition. The separate full analysis archive includes\n"
            "the code, detector cutouts and frozen responses for the replay in README.md.\n"
        ).encode()
    records = {k: digests[k] for k in files}
    records.update({k: hashlib.sha256(v).hexdigest() for k, v in extras.items()})
    manifest = "".join(f"{records[k]}  {k}\n" for k in sorted(records)).encode()
    print("Writing", dst.name, len(records), "files", flush=True)
    with ZipFile(dst, "x", compression=ZIP_DEFLATED) as z:
        for k in sorted(records):
            write_member(z, root + k, extras.get(k, k), k == "run.sh")
        write_member(z, root + MANIFEST, manifest)
    print("Checked", check(dst, root), "files in", dst.name, flush=True)
    dst.with_suffix(".zip.sha256").write_text(f"{sha(dst)}  {dst.name}\n")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument(
        "--verify", action="store_true", help="Verify both completed archives and sidecars only."
    )
    args = parser.parse_args()
    dst = args.destination.resolve()
    os.chdir(ROOT)
    if not args.verify and Path("queries.jsonl").exists():
        if not Path("input/lcr_spectra.npz").is_file():
            parser.error("Building the full archive requires the original detector inputs.")
        from verify import check_recipes
        check_recipes()
    entries = [
        (f"Gaia_BD_measurements_{DATE}.zip", "companion-measurements/"),
        (f"Gaia_BD_external_{DATE}.zip", "companion-data/"),
    ]
    if args.verify:
        for k, root in entries:
            actual = sha(dst / k)
            if (dst / (k + ".sha256")).read_text() != f"{actual}  {k}\n":
                raise ValueError(k)
            print(k, check(dst / k, root), "verified files", actual)
        return
    dst.mkdir(parents=True, exist_ok=True)
    if any((dst / (name + s)).exists() for name, _ in entries for s in ("", ".sha256")):
        raise FileExistsError("Output exists. Choose an empty destination.")
    full, small = inventory()
    trial = json.loads(Path("replay_check.json").read_text())
    for group in ("input", "results", "figures"):
        if trial[group]["count"] != sum(k.startswith(group + "/") for k in full):
            raise ValueError(group + " count changed after replay")
    hashes = {k: sha(k) for k in full}
    with open("archive.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["state"] == "frozen" and hashes[r["path"]] != r["sha256"]:
                raise ValueError(r["path"])
    with tempfile.TemporaryDirectory(prefix="bd-release-", dir=dst) as work:
        for (k, root), files in zip(entries, [small, full]):
            manifest = produce(Path(work) / k, files, hashes, root, files == small)
        for k, _ in entries:
            for suffix in ("", ".sha256"):
                p = Path(work) / (k + suffix)
                # Publish only after both archives have passed streamed checks.
                os.link(p, dst / p.name)
        Path(MANIFEST).write_bytes(manifest)


if __name__ == "__main__":
    main()
