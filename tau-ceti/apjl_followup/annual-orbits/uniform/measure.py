"""Recompute statistics of the two disjoint samples from the reduced visits."""
from pathlib import Path
from itertools import groupby
import numpy as np
import argparse, tempfile
from select_stars import *
from projection import design, analyze, projection, response

METRICS = ["precision", "equal", "rho50"]
ID = "source_id"
GEO_PERIODS = np.unique(np.r_[np.linspace(210.0, 510.0, 301), 365.25, 385.2])


def measure(visits, meta, cover, geometry=True):
    records = {}
    curves = {}
    for sid, it in groupby(visits, lambda r: r[ID]):
        assert sid not in records, sid
        selection = meta[sid]
        info = cover[sid]
        field = selection["run"] == "reference"
        D = design(list(it))
        assert (
            info["status"] == "ok"
            and len(D.t) == int(info["visits"])
            and sum(D.ccd) == int(info["ccd"])
        )
        track = None if field else projection(D, selection)
        z = {
            k: selection[k]
            for k in ("source_id", "G", "run", "band", "interval", "period", "order", "bp_rp")
        }
        z.update({k: info[k] for k in ("visits", "groups", "ccd", "saturated", "gate4", "b_ccd")})
        z["close_pairs"] = int(np.sum(np.diff(D.t) < 60.0 / 86400))
        z["region"] = int(sid) >> 59
        assert 0 <= z["region"] < 12
        if not field:
            z["q"] = float(selection["semi_major_axis"]) / float(
                selection["semi_major_axis_error"]
            )
        for m in METRICS:
            ans = analyze(D, track, m)
            key = "" if m == "precision" else m + "_"
            z.update({key + k: v for k, v in ans.items()})
        assert abs(z["offset"] - float(info["b_visit"])) < 1.0e-4, (z["offset"], info["b_visit"])
        if not field and geometry:
            q = response(D, GEO_PERIODS)
            curves[sid] = q
            z["annual"] = q[GEO_PERIODS == 365.25].item()
            z["at385"] = q[GEO_PERIODS == 385.2].item()
        records[sid] = z
        if len(records) % 300 == 0:
            print("Analyzed", len(records))
    assert {s for s in cover if cover[s]["status"] == "ok"} == set(records)
    return records, curves


def export(data, curves, path):
    for role, op in [("field", True), ("orbits", False)]:
        d = [r for r in data.values() if (r["run"] == "reference") == op]
        d.sort(
            key=lambda r: (
                TYPES.index(r["run"]),
                LABELS.index(r["band"]),
                DEFS.index(r["interval"]),
                int(r["order"]),
            )
        )
        if d:
            save(path / (role + ".tsv"), d)
    if curves:
        y = np.stack(list(curves.values()))
        lo, mid, hi = np.quantile(y, [0.1, 0.5, 0.9], axis=0)
        save(
            path / "circular.tsv",
            [
                dict(period=p, low=l, median=m, high=h)
                for p, l, m, h in zip(GEO_PERIODS, lo, mid, hi)
            ],
        )
        print("Median weighted annual response", mid[GEO_PERIODS == 365.25].item(), "N", len(y))


def run():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cache", type=Path, help="Also require --preview, for an incomplete data check"
    )
    ap.add_argument("--preview", type=Path)
    ap.add_argument("--skip-curve", action="store_true")
    opt = ap.parse_args()
    meta = index(OUT / "roster.tsv")
    if opt.cache is None:
        assert not opt.skip_curve
        cover = index(OUT / "coverage.tsv")
        assert set(meta) == set(cover)
        stream = read(DATA / "visits.tsv.gz")
        path = OUT
    else:
        assert opt.preview and opt.preview.resolve() != OUT.resolve()
        cover = index(opt.cache / "interim.tsv")
        files = [f for f in opt.cache.glob("*.tsv.gz") if f.with_suffix(".json").exists()]
        # An interim run may have older chunks. Keep each file only once.
        use = {}
        for f in files:
            h = json.loads(f.with_suffix(".json").read_text())
            if h["sources"][0]["source_id"] in cover:
                use[h["sources"][0]["packet"]] = f
        stream = itertools.chain.from_iterable(read(use[k]) for k in sorted(use))
        path = opt.preview
        path.mkdir(parents=True, exist_ok=True)
    data, curves = measure(stream, meta, cover, not opt.skip_curve)
    export(data, curves, path)
    print("Total stars analyzed", len(data))


if __name__ == "__main__":
    run()
