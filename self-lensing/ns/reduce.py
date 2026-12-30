"""Read Gaia@AIP VOTable TABLEDATA; explicitly interpret null array elements."""

from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
import xml.etree.ElementTree as ET


def rows(path):
    fields = []
    for _, el in ET.iterparse(path, events=["end"]):
        t = el.tag.split("}")[-1]
        if t == "FIELD":
            fields.append(el.attrib["name"])
        if t == "TR":
            assert len(el) == len(fields)
            yield dict(zip(fields, [c.text or "nan" for c in el]))
            el.clear()


def al(path):
    for d in rows(path):

        def arr(k):
            return np.fromstring(d[k].replace("None", "nan"), sep=" ")

        used = np.array(
            [v in ["True", "1", "true", "T"] for v in d["used_by_agis_al"].split()]
        )
        ti, pa, al, s = map(
            arr,
            [
                "obs_time_tcb",
                "scan_pos_angle",
                "centroid_pos_al",
                "centroid_pos_error_al",
            ],
        )
        if any(len(x) != 10 for x in (ti, pa, al, s, used)):
            continue
        p = float(d["parallax_factor_al"])
        bc = float(d["obs_time_bary_corr"])
        ix = used & (ti > 0) & (s > 0) & np.isfinite(ti + pa + al + s + p + bc)
        ix[0] = False
        if not ix.any():
            continue
        w = 1 / s[ix] ** 2

        def mean(z):
            return np.average(z[ix], weights=w)

        yield int(d["source_id"]), int(d["transit_id"]), (
            mean(ti) + bc
        ) / 8.64e13, mean(np.sin(np.radians(pa))), mean(
            np.cos(np.radians(pa))
        ), p, mean(
            al
        ), w.sum() ** -0.5, ix.sum()


def phot(path):
    keys = [
        b + "_" + k
        for b in ["g", "bp", "rp"]
        for k in ["obs_time", "flux", "flux_error"]
    ]
    for d in rows(path):
        yield [
            int(d["source_id"]),
            int(d["transit_id"]),
            int(d["g_n_obs"]),
            *[float(d[x]) for x in keys],
        ]


def btime(t):
    t = np.asarray(t, dtype=float)
    y = np.full_like(t, np.nan)
    j = (t > 0) & np.isfinite(t)
    y[j] = Time(2455197.5 + t[j], format="jd", scale="tcb").tdb.jd - 2457000.0
    return y


if __name__ == "__main__":
    import sys

    for path in map(Path, sys.argv[1:]):
        print(path, flush=True)
        if "astrometry" in path.name:
            a = pd.DataFrame(
                al(path), columns="source_id transit_id t sa ca pf y sig n".split()
            )
            a["btjd"] = btime(a.t)
        else:
            a = pd.DataFrame(
                phot(path),
                columns=["source_id", "transit_id", "n"]
                + [b + k for b in ["g", "bp", "rp"] for k in ["t", "f", "e"]],
            )
            for b in ["g", "bp", "rp"]:
                a[b + "t"] = btime(a[b + "t"])
        assert not a.duplicated(["source_id", "transit_id"]).any()
        print(path, len(a), a.source_id.nunique(), flush=True)
        a.to_parquet(path.with_suffix(".parquet"), index=False)
