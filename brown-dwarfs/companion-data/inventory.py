"""Copy the minimal list of Gaia search inputs. No network access required."""
import csv
import hashlib
from collections import defaultdict
from pathlib import Path

SOURCE = Path("../moons")
IMG = Path("../../../gaia-imaging-20261224")
SUPP = {
    "6412595290592307840": ("epsilon Indi A", "primary"),
    "6412596012147286784": ("epsilon Indi Ba", "benchmark"),
    "6412596012148550528": ("epsilon Indi Bb", "benchmark"),
    "5353626573566855040": ("Luhman 16 A", "benchmark"),
    "5353626573563200384": ("Luhman 16 B", "benchmark"),
    "2885863400349980288": ("CD-35 2722 A", "primary"),
    "2885863400350524160": ("CD-35 2722 B", "benchmark"),
    "6843672087120107264": ("HD 206893 A", "primary"),
}
FOCUS = [
    "5809399363316630912",
    "6212595980924278144",
    "4111704752338441856",
    "1566378730380179712",
    "6659099681507716736",
    "4649547258951535232",
]


def read(p):
    with open(p, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(p, rows, cols=None):
    rows = list(rows)
    if cols is None:
        cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, cols, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def targets():
    searched = read(SOURCE / "results/searched.csv")
    names = {r["source_id"]: r["name"] for r in searched}
    roles = {s: "search" for s in names}
    assoc = defaultdict(list)
    for r in searched:
        t, p = r["source_id"], r["companion_id"]
        if p:
            if p not in names:
                names[p] = r["companion"]
                roles[p] = "reference"
            assoc[p].append(t)
            assoc[t].append(p)
    for s, (name, role) in SUPP.items():
        assert s not in names
        names[s] = name
        roles[s] = role
    ids = list(SUPP)
    for a, b in [(0, 1), (0, 2), (1, 2), (3, 4), (5, 6)]:
        assoc[ids[a]].append(ids[b])
        assoc[ids[b]].append(ids[a])
    out = [
        dict(
            source_id=s,
            name=names[s],
            role=roles[s],
            focus=1 + FOCUS.index(s) if s in FOCUS else "",
            links="|".join(sorted(set(assoc[s]))),
        )
        for s in names
    ]
    assert len(names) == 226 + len(SUPP) and len(searched) == 132
    save("input/sources.csv", out)
    save(
        "input/search.csv",
        searched,
        "source_id name companion_id companion sep_arcsec ra_deg dec_deg search_parallax_mas g_mag host_mj mass_basis note source_url".split(),
    )


if __name__ == "__main__":
    targets()
