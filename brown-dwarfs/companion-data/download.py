"""Record the original retrieval plan and optionally recover missing inputs.

Default mode lists sizes without contacting remote services. The packaged
analysis replays off line. Archive responses can change even for identical
catalogue queries, so a fresh response never replaces a frozen file.
"""
import argparse
import json
import os
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path
from urllib.parse import urlsplit

from inventory import read, save, sha

SKY = "https://etimecalret-002.eso.org/observing/etc"


def packed_queries():
    """Read the Git copy of the collection without creating thousands of files."""
    packed = Path("queries.jsonl")
    if not packed.is_file():
        return {}
    result = {}
    with packed.open(encoding="utf-8") as inp:
        for line in inp:
            record = json.loads(line)
            key = record["key"]
            if not re.fullmatch(r"[A-Za-z0-9_.+-]+", key) or key in result:
                raise ValueError(f"Unexpected or repeated query key {key!r}")
            result[key] = record
    return result


def unpack_queries():
    """Restore individual request files, leaving existing content unchanged."""
    records = packed_queries()
    if not records:
        raise ValueError("queries.jsonl is required for this operation")
    Path("queries").mkdir(exist_ok=True)
    for key, item in records.items():
        path = Path("queries") / (key + ".json")
        content = (json.dumps(item, indent=2, ensure_ascii=False) + "\n").encode()
        if path.is_file():
            if path.read_bytes() != content:
                raise ValueError(f"Existing recipe differs: {path}")
        else:
            with path.open("xb") as out:
                out.write(content)
    print("Restored or verified", len(records), "request recipes")


def plans():
    for q in sorted(Path("queries").glob("*.json")):
        r = json.loads(q.read_text())
        assert q.stem == r["key"]
        yield dict(key=q.stem, service=r["service"], path=r["path"], recipe=str(q), url=r["url"])
    for q in sorted(Path("input").glob("sky_*.json")):
        yield dict(
            key=q.stem,
            service="skycalc",
            path="raw/" + q.stem + ".fits",
            recipe=str(q),
            url=SKY + "/bin/script/skycalc_api.py",
        )


def inventory():
    records = []
    covered = set()
    for d in plans():
        p = Path(d["path"])
        assert p.parts[0] in ("scratch", "raw") and p not in covered
        covered.add(p)
        present = p.is_file()
        tag = ("frozen" if p.parts[0] == "raw" else "optional") if present else "unused"
        records.append(
            dict(
                **d,
                state=tag,
                bytes=p.stat().st_size if present else 0,
                sha256=sha(p) if present else "",
            )
        )
    assert not [p for p in Path("raw").rglob("*") if p.is_file() and p not in covered]
    if Path("archive.csv").is_file():
        current = {d["key"]: d["sha256"] for d in records}
        missing = [
            r["key"]
            for r in read("archive.csv")
            if r["sha256"] and current.get(r["key"]) != r["sha256"]
        ]
        if missing:
            raise ValueError("Original bytes have changed or are absent. Check " + str(missing[:4]))
    save("archive.csv", records)
    return records


def get(url, out, extra=()):
    if urlsplit(url).scheme not in ("http", "https"):
        raise ValueError(url)
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--proto",
            "=http,https",
            "--connect-timeout",
            "30",
            "--max-time",
            "900",
            "--retry",
            "2",
            *extra,
            "-o",
            str(out),
            "--",
            url,
        ],
        check=True,
    )


def fetch(r):
    dst = Path(r["path"])
    if dst.is_absolute() or ".." in dst.parts or dst.parts[0] not in ("raw", "scratch"):
        raise ValueError(dst)
    if dst.is_file():
        if sha(dst) != r["sha256"]:
            raise ValueError("existing file differs")
        return
    dst.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=dst.parent) as root:
        p = Path(root) / "response"
        if r["service"] == "skycalc":
            inp = Path(r["recipe"])
            assert inp == Path("input") / (r["key"] + ".json")
            get(r["url"], p, ["--data-binary", "@" + str(inp)])
            reply = json.loads(p.read_text())
            if reply["status"] != "success" or not re.fullmatch("[a-zA-Z0-9_.-]+", reply["tmpdir"]):
                raise ValueError("SkyCalc response")
            get(SKY + "/tmp/" + reply["tmpdir"] + "/skytable.fits", p)
        elif r["service"] == "zenodo":
            recipe = Path(r["recipe"])
            if recipe.is_file():
                q = json.loads(recipe.read_text())
            else:
                q = packed_queries()[r["key"]]
            lo, hi = int(q["start"]), int(q["end"])
            assert 0 <= lo <= hi and hi-lo+1 == int(r["bytes"])
            get(r["url"], p, ["--range", f"{lo}-{hi}", "--max-filesize", str(hi-lo+1)])
        else:
            get(r["url"], p)
        if sha(p) != r["sha256"]:
            raise ValueError("response differs from snapshot, discarded")
        # A hard link prevents a concurrent writer from being overwritten.
        os.link(p, dst)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument(
        "--inventory",
        action="store_true",
        help="Record the full acquisition workspace, including optional parent files",
    )
    mode.add_argument(
        "--fetch",
        action="store_true",
        help="Try to recover missing files, accepting only exact content",
    )
    mode.add_argument(
        "--check", action="store_true", help="Compare stored checksums without downloading"
    )
    mode.add_argument("--unpack-queries", action="store_true",
                      help="Restore individual JSON requests from the compact repository ledger")
    ap.add_argument("--state", choices=["frozen", "optional", "all"], default="frozen")
    ap.add_argument(
        "--keys", default=".*", help="Regular expression matched against the entire query key"
    )
    args = ap.parse_args()
    if args.unpack_queries:
        unpack_queries()
        return
    records = inventory() if args.inventory else read("archive.csv")
    subset = [
        r
        for r in records
        if r["state"] != "unused"
        and args.state in ("all", r["state"])
        and re.fullmatch(args.keys, r["key"])
    ]
    print(
        len(subset),
        "files,",
        round(sum(int(r["bytes"]) for r in subset) / 2 ** 20, 2),
        "MiB",
        dict(Counter(r["service"] for r in subset)),
    )
    failed = 0
    if args.fetch or args.check:
        for r in subset:
            try:
                if args.fetch:
                    fetch(r)
                elif sha(Path(r["path"])) != r["sha256"]:
                    raise ValueError("digest differs")
            except Exception as exc:
                failed += 1
                print(r["key"], str(exc), flush=True)
        if failed:
            raise SystemExit(f"{failed} files unavailable or changed")


if __name__ == "__main__":
    main()
