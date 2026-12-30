"""Audit public NGTS field coverage by reading the two ESO data release documents."""

from pathlib import Path
import csv, hashlib, math, os, re, subprocess, urllib.request

BASE = Path(__file__).resolve().parent
CACHE = Path(os.getenv("NGTS_CACHE", BASE / "cache"))
URLS = {
    "dr1doc": "https://www.eso.org/rm/api/v1/public/releaseDescriptions/122",
    "dr2": "https://www.eso.org/rm/api/v1/public/releaseDescriptions/154",
    "all": "https://www.eso.org/qi/catalog/list",
}
TICS = {119830871: (333.679991, 40.083388), 52869343: (102.073642, -33.017858)}


def load(name):
    CACHE.mkdir(exist_ok=True, parents=True)
    p = CACHE / name
    if not p.is_file():
        with urllib.request.urlopen(URLS[name], timeout=90) as r:
            blob = r.read()
        if name != "all":
            assert blob.startswith(b"%PDF")
        p.write_bytes(blob)
    return p


def parse(name):
    data = (
        subprocess.check_output(["pdftotext", "-layout", str(load(name)), "-"])
        .decode()
        .replace("−", "-")
    )
    rows = re.findall(r"NG(\d{2})(\d{2})([-+]\d{2})(\d{2})\s+8\d\d\s+\d+\s+\d+", data)
    fields = {}
    for h, m, d, s in rows:
        ra = 15 * (int(h) + int(m) / 60)
        dec = (abs(int(d)) + int(s) / 60) * (-1 if d.startswith("-") else 1)
        fields["NG" + h + m + d + s] = (ra, dec)
    assert len(fields) == len(rows) == (24 if name == "dr1doc" else 72)
    return fields


def distance(a, b):
    ra, dec = map(math.radians, a)
    r, d = map(math.radians, b)
    hav = (
        math.sin((dec - d) / 2) ** 2
        + math.cos(dec) * math.cos(d) * math.sin((ra - r) / 2) ** 2
    )
    return math.degrees(2 * math.asin(math.sqrt(hav)))


def main():
    doc = load("all").read_text()
    ngts = [
        r
        for r in re.findall(r"<tr\b[^>]*>(.*?)</tr>", doc, re.S | re.I)
        if "<i>NGTS</i>" in r
    ]
    ids = sorted(int(re.search(r"/qi/catalog/show/(\d+)", r).group(1)) for r in ngts)
    assert ids == [341, 342] and all(
        re.search(r"<td>2</td>", r) for r in ngts
    ), "Recheck releases"
    first, second = parse("dr1doc"), parse("dr2")
    assert first.items() <= second.items()
    with (BASE / "coverage.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "tic",
                "ra_deg",
                "dec_deg",
                "release",
                "n_fields",
                "nearest_field",
                "nominal_sep_deg",
                "n_within_3deg",
            ]
        )
        for tic, coord in TICS.items():
            for label, fields in [("DR1", first), ("DR2", second)]:
                sep = sorted((distance(coord, p), k) for k, p in fields.items())
                w.writerow(
                    [
                        tic,
                        *coord,
                        label,
                        len(fields),
                        sep[0][1],
                        round(sep[0][0], 6),
                        sum(s <= 3 for s, k in sep),
                    ]
                )
    with (BASE / "public_sources.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "url", "sha256"])
        for k, u in URLS.items():
            w.writerow([k, u, hashlib.sha256(load(k).read_bytes()).hexdigest()])
    print((BASE / "coverage.csv").read_text())


if __name__ == "__main__":
    main()
