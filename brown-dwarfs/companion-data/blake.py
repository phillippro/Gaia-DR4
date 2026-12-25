"""Positional crossmatch of Blake et al. 2010 Tables 1 and 2."""
import math
import re
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from inventory import read, save
from queries import catalog

GJ = "5125415028162047488"


def positions(path):
    # Optional reproduction from pdftotext -layout on arXiv:1008.3874.
    s = Path(path).read_text().replace("−", "-").replace("–", "-")
    t = re.findall(
        r"^ *(\S+) +(\d\d) +(\d\d) +(\d\d\.\d+) +([+-]\d\d) +(\d\d) +(\d\d\.\d+) +([\d.]+) +([\d.]+) +(\S+)",
        s,
        re.M,
    )
    rows = []
    for name, h, m, b, x, y, z, j, k, sp in t:
        ra = (float(h) + float(m) / 60 + float(b) / 3600) * 15
        de = math.copysign(abs(float(x)) + float(y) / 60 + float(z) / 3600, float(x))
        rows.append(dict(name=name, ra=ra, dec=de, spt=sp))
    assert len(rows) == 59, len(rows)
    save("input/blake_positions.csv", rows)


def data():
    raw = Path("raw/blake2.tsv").read_text().splitlines()
    rows = [
        dict(zip("row name hjd rv_kms sigma_kms".split(), [q.strip() for q in a.split("\t")]))
        for a in raw
        if a.strip() and a.strip()[0].isdigit()
    ]
    assert len(rows) == 273 and [int(r["row"]) for r in rows] == list(range(1, 274))
    return rows


def run():
    sources = catalog()
    coords = read("input/blake_positions.csv")
    rv = data()
    assert set(r["name"] for r in coords) == set(r["name"] for r in rv)
    out = []
    times = []
    for c in coords:
        ra, dec = float(c["ra"]), float(c["dec"])
        matches = []
        for sid, r in sources.items():
            dt = 2000.0 - float(r["ref_epoch"])
            dra = ((float(r["ra"]) - ra + 180) % 360 - 180) * math.cos(
                math.radians(dec)
            ) * 3600 + dt * float(r["pmra"] or 0) / 1000
            dde = (float(r["dec"]) - dec) * 3600 + dt * float(r["pmdec"] or 0) / 1000
            sep = math.hypot(dra, dde)
            if sep <= 3:
                matches.append((sep, sid, r["name"]))
        if not matches:
            continue
        matches.sort()
        ids = "|".join([k for _, k, _ in matches])
        names = "|".join([k for _, _, k in matches])
        tag = (
            "wide secondary"
            if ids == GJ
            else "multiple Gaia matches"
            if len(matches) > 1
            else "known BC photocentre"
        )
        obs = [r for r in rv if r["name"] == c["name"]]
        times.extend([dict(**r, source_ids=ids, status=tag) for r in obs])
        t, y, s = np.array([[float(r[k]) for r in obs] for k in ["hjd", "rv_kms", "sigma_kms"]])
        for j in [0.0, 0.25, 0.5]:
            err = np.hypot(s, j)
            mean = np.average(y, weights=err ** -2)
            q = np.sum(((y - mean) / err) ** 2)
            out.append(
                dict(
                    **c,
                    source_ids=ids,
                    targets=names,
                    separation_arcsec="|".join(f"{x:.3f}" for x, _, _ in matches),
                    status=tag,
                    n=len(obs),
                    span_days=np.ptp(t),
                    min_hjd=t.min(),
                    max_hjd=t.max(),
                    jitter=j,
                    weighted_rv=mean,
                    formal_error=1 / np.sqrt(np.sum(err ** -2)),
                    median_internal=np.median(s),
                    observed_range=np.ptp(y),
                    chi2=q,
                    df=len(obs) - 1,
                    tail=chi2.sf(q, len(obs) - 1),
                )
            )
            if j == 0:
                print(
                    c["name"],
                    names,
                    len(obs),
                    round(np.ptp(t), 2),
                    round(mean, 3),
                    round(chi2.sf(q, len(obs) - 1), 5),
                )
    save("results/blake_summary.csv", out)
    save("results/blake_times.csv", times)


if __name__ == "__main__":
    run()
