"""Package the completed study with its primary measurements and checksums."""
import argparse
import hashlib
import json
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PREFIX = "gaia-bd-moons/"


def members():
    """Include only the study files and the responses named in the provenance ledgers."""
    root_files = {".gitignore", "requirements.txt", "explorer_template.html", "test_explorer.js"}
    root_files.update(
        [
            "inputs.csv",
            "pair_inputs.csv",
            "additional_ids.csv",
            "sheet_hosts.csv",
            "targets.csv",
            "nirspec.csv",
            "nss.adql",
            "nearby.adql",
        ]
    )
    for p in ROOT.iterdir():
        if p.is_file() and (p.suffix in (".py", ".md") or p.name in root_files):
            yield p
    results = ROOT / "results"
    validation = json.loads((results / "validation.json").read_text())
    if not validation["checked_raw_bytes"]:
        raise ValueError("Validate the raw observations before packaging")
    for p in results.iterdir():
        if p.suffix in (".json", ".csv", ".pdf", ".png", ".html"):
            yield p
    yield ROOT / "output/pdf/gaia-companion-search.pdf"
    count = 0
    for p in results.glob("*provenance.json"):
        for record in json.loads(p.read_text()):
            name = record["name"]
            if Path(name).name != name or not name.endswith(".csv"):
                raise ValueError(f"Invalid response name {name}")
            raw = ROOT / "observed" / name
            meta = raw.with_suffix(".json")
            if json.loads(meta.read_text()) != record:
                raise ValueError(f"Check metadata in {meta}")
            if hashlib.sha256(raw.read_bytes()).hexdigest() != record["sha256"]:
                raise ValueError(f"Check raw data in {raw}")
            count += 1
            yield raw
            yield meta
    if count != validation["verified_responses"]:
        raise ValueError("Different response counts")


def verify_archive(path):
    with zipfile.ZipFile(path, "r") as z:
        names = z.namelist()
        if len(names) != len(set(names)):
            raise ValueError("Duplicate file in ZIP")
        expected = z.read(PREFIX + "SHA256SUMS").decode("utf-8").splitlines()
        checked = set()
        for line in expected:
            checksum, item = line.split("  ", 1)
            filename = PREFIX + item
            if item.startswith("/") or ".." in item.split("/"):
                raise ValueError("Unexpected archive path")
            if filename in checked or checksum != hashlib.sha256(z.read(filename)).hexdigest():
                raise ValueError(f"Check archive member {item}")
            checked.add(filename)
        if checked | {PREFIX + "SHA256SUMS"} != set(names):
            raise ValueError("Unlisted archive member")
    return len(expected)


def assemble(path):
    path = path.resolve()
    path.parent.mkdir(exist_ok=True, parents=True)
    if path.exists():
        raise FileExistsError(path)
    paths = sorted(members())
    if len(paths) != len(set(paths)):
        raise ValueError("Duplicate study files")
    lines = []
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".zip") as handle:
        with zipfile.ZipFile(handle, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
            for src in paths:
                if not src.is_file() or src.is_symlink() or ROOT not in src.resolve().parents:
                    raise ValueError(f"Unusable member {src}")
                data = src.read_bytes()
                rel = src.relative_to(ROOT).as_posix()
                checksum = hashlib.sha256(data).hexdigest()
                lines.append(f"{checksum}  {rel}\n")
                z.write(src, PREFIX + rel)
            z.writestr(PREFIX + "SHA256SUMS", "".join(lines))
        handle.flush()
        count = verify_archive(handle.name)
        # Create the requested path without overwriting an existing copy.
        handle.seek(0)
        with path.open("xb") as target:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                target.write(chunk)
    if verify_archive(path) != count:
        raise ValueError("Incomplete archive")
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    n = verify_archive(args.file) if args.verify else assemble(args.file)
    print("Verified", n, "checksums in", args.file)
