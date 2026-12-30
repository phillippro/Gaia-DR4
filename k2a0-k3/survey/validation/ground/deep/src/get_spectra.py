"""Retrieve only public spectra used here. Never replace a differing local observation."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
LEGACY = ROOT.parents[3] / "nbody/follow"
MANIFEST = ROOT / "queries/spectra.json"


def validate(path, item):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() == item["sha256"]:
        return
    # LAMOST may compress the same FITS data with a different gzip header.
    if "uncompressed_sha256" in item:
        payload = gzip.decompress(data) if data.startswith(b"\x1f\x8b") else data
        if hashlib.sha256(payload).hexdigest() == item["uncompressed_sha256"]:
            return
    raise ValueError(f"Checksum mismatch for {item['file']}. Review the archive revision.")


def obtain(item, check):
    name = item["file"]
    if Path(name).name != name or not item["url"].startswith("https://"):
        raise ValueError(name)
    target = ROOT / "raw" / name
    for p in (target, LEGACY / name):
        if p.is_file():
            validate(p, item)
            return
    if check:
        raise FileNotFoundError(name)
    target.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        part = Path(tmp) / name
        with urlopen(item["url"], timeout=180) as source, part.open("wb") as fp:
            shutil.copyfileobj(source, fp)
        validate(part, item)
        # A file created concurrently by another reduction must not be replaced.
        try:
            os.link(part, target)
        except FileExistsError:
            validate(target, item)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=["all", "tau", "stkm", "optical"], default="all")
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    groups = {args.group}
    if args.group in {"tau", "stkm"}:
        groups.add("template")
    count = 0
    failures = []
    for item in json.loads(MANIFEST.read_text()):
        if args.group != "all" and item["group"] not in groups:
            continue
        try:
            obtain(item, args.check_only)
            count += 1
        except (ValueError, OSError) as err:
            failures.append(f"{item['file']}  {err}")
    print(f"Verified {count} spectra and wavelength files.")
    if failures:
        raise SystemExit("\n".join(failures))


if __name__ == "__main__":
    main()
