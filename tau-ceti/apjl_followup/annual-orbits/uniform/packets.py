"""Map public epoch data to the selected sources without measuring them."""
from select_stars import *
from urllib.parse import urlsplit, parse_qs
import sys


def make_jobs(root, part, size=18):
    rows = choose(part)
    ids = [r["source_id"] for r in rows]
    used = {}
    root = Path(root)

    def add(sid, k):
        if not (root / k).is_file() and (root / (k + ".gz")).is_file():
            k += ".gz"
        assert (root / k).is_file(), k
        used.setdefault(sid, k)

    for tag, name in [("epoch_provenance", "batch"), ("field_coverage", "batch")]:
        for r in read(root / "out" / (tag + ".tsv")):
            add(r["source_id"], "raw/" + r[name])
    for tag in ["orbit", "field"]:
        for r in read(root / "magnitude_extension/data" / (tag + "_stars.tsv")):
            add(r["source_id"], "magnitude_extension/raw/" + r["packet"])
    for tag in ["bright", "faint", "check", "orbit", "focus"]:
        for r in read(root / "across_G/results" / (tag + "_fits.tsv")):
            add(r["source_id"], "across_G/raw/" + r["packet"])
    for r in read(root / "mechanism/data/previous_fits.tsv"):
        add(r["source_id"], "mechanism/raw/comparison.csv.gz")
    for tag in ["new", "check"]:
        for p in sorted((root / "mechanism/raw").glob(tag + "_*.csv")):
            for sid in {s.split(b",", 2)[1].decode() for s in p.read_bytes().splitlines()[1:]}:
                add(sid, "mechanism/raw/" + p.name)
    missing = [i for i in ids if i not in used]
    jobs = {}
    for k in range(0, len(missing), size):
        name = part + "_%03d.csv" % (k // size)
        subset = missing[k : k + size]
        jobs[name] = epoch(subset)
        used.update({i: "new/" + name for i in subset})
    print(part, "cached", len(ids) - len(missing), "new", len(missing), "jobs", len(jobs))
    save(DATA / (part + "_packet_map.tsv"), [dict(source_id=i, packet=used[i]) for i in ids])
    dump(DATA / (part + "_urls.json"), jobs)


if __name__ == "__main__":
    make_jobs(Path(sys.argv[1]), sys.argv[2])
