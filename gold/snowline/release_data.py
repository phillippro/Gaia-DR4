"""Check the published results or restore only the optional frozen fit inputs.

Use Python 3.9 or newer. Files outside the input manifests are never extracted.
Existing files are verified before any new file is added.
"""
import argparse
from hashlib import sha256
import os
from pathlib import Path, PurePosixPath
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
ARCHIVE = "Snowline_selection_2026-12-24.zip"
ARCHIVE_HASH = "6c3476815882e1d4a2c60bbfb2649b281da3d9f768b40a16bd1ee490b1178b60"
HANDOFF = "Snowline_postdoc_2026-12-24.zip"
INPUTS = ("selection/inputs", "outer_orbits/inputs", "outer_orbits/inventory/inputs")
RESULTS = ("selection/results", "selection/mass_mix/results", "outer_orbits/results",
           "outer_orbits/inventory/results")
PREFIX = "gold/snowline/"
BLOCK = 1024 * 1024


def digest(stream):
    h = sha256()
    for chunk in iter(lambda: stream.read(BLOCK), b""):
        h.update(chunk)
    return h.hexdigest()


def check_file(path, expected):
    if path.is_symlink() or not path.is_file():
        raise ValueError("Missing or invalid file: " + str(path))
    with path.open("rb") as src:
        if digest(src) != expected:
            raise ValueError("Checksum mismatch: " + str(path))


def manifest(directory):
    table = {}
    for line in (directory / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        sha, name = line.split("  ", 1)
        rel = PurePosixPath(name)
        if (rel.is_absolute() or ".." in rel.parts or "\\" in name
                or name != str(rel) or len(sha) != 64 or name in table):
            raise ValueError("Invalid manifest entry: " + name)
        table[name] = sha
    return table


def check_tree():
    optional = {}
    verified = 0
    for folder in INPUTS + RESULTS:
        directory = ROOT / folder
        for name, expected in manifest(directory).items():
            path = directory / name
            if path.resolve() != path or not path.resolve().is_relative_to(directory):
                raise ValueError("Unexpected path or symbolic link: " + str(path))
            if folder in INPUTS and path.suffix in (".npz", ".parquet"):
                if not path.exists():
                    optional[path] = expected
                    continue
            check_file(path, expected)
            verified += 1
    print("Verified", verified, "files against the selection and orbit manifests.")
    return optional


def check_handoff():
    expected, name = (ROOT / (HANDOFF + ".sha256")).read_text().strip().split("  ", 1)
    if name != HANDOFF:
        raise ValueError("Unexpected package name")
    check_file(ROOT / name, expected)
    with zipfile.ZipFile(ROOT / name) as z:
        for key in z.namelist():
            if not key.startswith("Snowline_postdoc/"):
                raise ValueError("Unexpected package path")
            item = key.split("/", 1)[1]
            if item == "SHA256SUMS":
                continue
            local = ROOT / item if item.startswith("rv_feasibility/") else ROOT / "postdoc" / item
            with z.open(key) as src:
                check_file(local, digest(src))
    print("Verified the handoff archive and its matching files in the checkout.")


def restore(archive, missing):
    if not missing:
        return
    check_file(archive, ARCHIVE_HASH)
    with zipfile.ZipFile(archive) as z:
        if len(set(z.namelist())) != len(z.namelist()):
            raise ValueError("Duplicate entry in the data package")
        for path, expected in sorted(missing.items()):
            key = PREFIX + path.relative_to(ROOT).as_posix()
            path.parent.mkdir(parents=True, exist_ok=True)
            # Keep a partial copy separate until its checksum is verified.
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as out:
                tmp = Path(out.name)
                try:
                    h = sha256()
                    with z.open(key) as src:
                        for chunk in iter(lambda: src.read(BLOCK), b""):
                            h.update(chunk)
                            out.write(chunk)
                    if h.hexdigest() != expected:
                        raise ValueError("Checksum mismatch for " + key)
                    out.close()
                    os.link(tmp, path)  # Never overwrite an existing file.
                finally:
                    tmp.unlink(missing_ok=True)
    print("Restored", len(missing), "frozen inputs from", archive.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--restore", type=Path, metavar="ZIP", help="read the original " + ARCHIVE)
    parser.add_argument("--require-full", action="store_true", help="fail if any optional file is absent")
    args = parser.parse_args()
    check_handoff()
    missing = check_tree()
    if args.restore:
        restore(args.restore, missing)
        missing = check_tree()
    if missing:
        print(len(missing), "optional frozen fit files are absent. The compact checks are available.")
        if args.require_full or args.restore:
            raise SystemExit("Full replay requires the complete selection archive.")
    else:
        print("All frozen inputs for the full replay are present.")


if __name__ == "__main__":
    main()
