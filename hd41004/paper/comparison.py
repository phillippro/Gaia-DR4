"""External checks on the astrometric period test. All stars use released AL."""
from collections import defaultdict
import numpy as np
from observations import b, gw, INPUT, OUT, FILES, archived_records, controls
from predict import flexible, groups

BENCH = {
    "1210681844007239040": ("HD 137510", 798.2, 0.402),
    "4415515934099120768": ("HD 136118", 1191.0, 0.35),
}


def compress(entries, agis=True):
    cells = []
    for a in entries:
        if a["g_class"] != "0":
            continue
        arrays = gw.decode(a, gw.AST_COLUMNS + ("scan_pos_angle",))
        pa = gw.numeric(a["parallax_factor_al"])
        correction = gw.numeric(a["obs_time_bary_corr"])
        if not np.isfinite([correction, pa]).all():
            continue
        idx = (arrays["used_by_agis_al"] if agis else np.ones(10, bool)).copy()
        idx[0] = False
        t = (arrays["obs_time_tcb"] + correction) / 3.15576e16 - 7.5
        h = np.deg2rad(arrays["scan_pos_angle"])
        c = arrays["colour_factor_al"]
        y = arrays["centroid_pos_al"]
        idx &= np.isfinite([t, h, c, y]).all(axis=0)
        if not idx.any():
            continue
        med = lambda v: np.median(v[idx])
        cells.append(
            dict(
                transit_id=a["transit_id"],
                t=med(t),
                h=med(h),
                p=pa,
                c=med(c),
                bjd_tcb=b.EPOCH + b.YEAR * med(t),
                n=sum(idx),
                gaia=med(y),
            )
        )
    if not cells:
        return None
    cells.sort(key=lambda x: x["t"])
    d = {k: np.array([r[k] for r in cells]) for k in cells[0]}
    d["group"] = groups(d)
    return d


def run():
    entries = defaultdict(list)
    val = [r["source_id"] for r in controls() if r["role"] == "holdout"]
    for key, meta in FILES.items():
        if not key.endswith("_EPOCH_ASTROMETRY.zip"):
            continue
        for a in archived_records(INPUT / key, meta["source_ids"]):
            if a["source_id"] in val or a["source_id"] in BENCH:
                entries[a["source_id"]].append(a)
    table = []
    input_rows = []
    for sid in list(BENCH) + val:
        if not entries[sid]:
            raise ValueError("missing comparison star")
        if sid in BENCH:
            name, per, e = BENCH[sid]
            periods = (per, per * (963 / 821 if per < 900 else 821 / 963))
        else:
            name, periods, e = "control", (821, 963), 0.74
        d = compress(entries[sid])
        if d is None or len(d["t"]) < 20:
            raise ValueError(f"insufficient common sample at {sid}")
        fits = flexible(d, ("gaia",), periods=periods, e=e, write=False)
        for j, r in enumerate(fits):
            table.append(
                dict(
                    name=name,
                    source_id=sid,
                    n=sum(d["n"]),
                    transits=len(d["t"]),
                    groups=max(d["group"]),
                    e=e,
                    trial=j,
                    **r,
                )
            )
        for i in range(len(d["t"])):
            input_rows.append(dict(source_id=sid, **{k: d[k][i] for k in d}))
        print(
            name,
            sid,
            len(d["t"]),
            max(d["group"]),
            [round(v["test_rms"], 4) for v in fits],
            flush=True,
        )
    b.write_table(OUT / "comparison_stars.tsv", table)
    b.write_table(OUT / "comparison_transits.tsv", input_rows)


if __name__ == "__main__":
    run()
