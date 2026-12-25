"""SDSS family spectroscopy. Keep published, optical and IR scale choices separate."""
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from atmosphere import C
from inventory import save
from queries import catalog


def rows(path):
    with open(path, encoding="utf-8-sig") as h:
        assert h.readline().strip() == "#Table1"
        table = csv.DictReader(h)
        assert table.fieldnames, path
        fields = [k.lower() for k in table.fieldnames]
        yield from [dict(zip(fields, r.values())) for r in table if r]


def assign(src, ra, dec, mjd):
    # Optical coordinates can be from both old imaging and actual pointings.
    # APOGEE identifiers often refer to 2MASS. Search the PM segment from
    # 1997 through the observation, allowing for a later J2016 position.
    candidates = []
    yr = (float(mjd) - 51544.5) / 365.25 + 2000.0
    for sid, q in src.items():
        da = (ra - float(q["ra"]) + 180) % 360 - 180
        if abs(dec - float(q["dec"])) > 0.25:
            continue
        dx = np.array([da * np.cos(np.deg2rad(dec)), dec - float(q["dec"])]) * 3600.0
        mu = np.array([float(q["pmra"] or 0), float(q["pmdec"] or 0)]) * 0.001
        off = dx @ mu / max(mu @ mu, 1.0e-12)
        t = float(q["ref_epoch"])
        near = np.clip(off, 1997.0 - t, max(2017.5, yr) - t)
        candidates.append(
            (
                np.linalg.norm(dx - near * mu),
                sid,
                np.linalg.norm(dx - (yr - t) * mu),
                np.linalg.norm(dx - (2000 - t) * mu),
            )
        )
    if not candidates:
        return
    a = sorted(candidates)
    closest, sid, dist, zero = a[0]
    other = min((r[0] for r in a[1:]), default=1.0e6)
    status = (
        "isolated position"
        if closest <= 1.5 and other > 3.0 and other - closest > 2.0
        else "ambiguous"
        if closest <= 2.5
        else "field"
    )
    q = src[sid]
    return dict(
        source_id=sid,
        name=q["name"],
        role=q["role"],
        offset_arcsec=closest,
        obs_offset=dist,
        j2000_offset=zero,
        next_sid=a[1][1] if len(a) > 1 and other < 60 else "",
        next_offset=other if other < 60 else "",
        match=status,
    )


def num(x, k):
    try:
        return float(x[k])
    except (ValueError, TypeError, KeyError):
        return np.nan


def extract():
    src = catalog()
    out = []
    seen = set()
    qs = []
    for p in sorted(Path("queries").glob("sd_*.json")):
        d = json.loads(p.read_text())
        key = d["key"]
        typ = key.split("_")[1]
        if typ not in ["mwm", "sp19", "spec", "ap17", "ap19"]:
            continue
        path = Path(d["path"])
        r = list(rows(path))
        assert len(r) < d["limit"]
        qs.append(dict(query=key, table=typ, rows=len(r), sources=len(d["targets"])))
        for x in r:
            col = "plug_" if typ == "sp19" else ""
            ra, dec, mjd = num(x, col + "ra"), num(x, col + "dec"), num(x, "mjd")
            if not np.isfinite(ra + dec + mjd):
                continue
            identifier = (
                x.get("file")
                or x.get("spec_file")
                or x.get("specobjid")
                or str(x["sdss_id"]) + "_" + x["mjd"]
            )
            if (typ, identifier) in seen:
                continue
            seen.add((typ, identifier))
            a = assign(src, ra, dec, mjd)
            if not a:
                continue
            other = ""
            comment = ""
            if typ in ("ap17", "ap19"):
                ir = typ == "ap19"
                v = num(x, "vrad" if ir else "vhelio")
                err = num(x, "vrelerr")
                snr = num(x, "snr")
                flag = x["starflag"]
                other = num(x, "xcorr_vrad" if ir else "xcorr_vhelio")
                trusted = (
                    flag == "0"
                    and snr > 20
                    and abs(v) < 500
                    and 0 < err < 5.0
                    and (not ir or x.get("n_components") == "1")
                )
                comment = (
                    "visit RV with pipeline relative error"
                    if trusted
                    else "flag, weak spectrum, error or multiple CCF peaks"
                )
            else:
                trusted = False
                if typ == "mwm":
                    v = num(x, "xcsao_v_rad")
                    err = num(x, "xcsao_e_v_rad")
                    snr = num(x, "snr")
                    flag = x["zwarning_flags"]
                    comment = "alternate BOSS processing, check duplicate exposures"
                else:
                    v = num(x, "z") * C
                    err = num(x, "zerr" if typ == "spec" else "z_err") * C
                    snr = num(x, "snmedian_z" if typ == "spec" else "sn_median_z")
                    flag = x["zwarning"]
                    comment = "optical c z diagnostic only"
                    if typ == "sp19":
                        other = num(x, "xcsao_rv")
            usable = trusted and a["match"] == "isolated position"
            out.append(
                dict(
                    **a,
                    query=key,
                    origin=typ,
                    identifier=identifier,
                    apogee_id=x.get("apogee_id", ""),
                    spec_class=x.get("class", ""),
                    subtype=x.get("subclass", ""),
                    ra=ra,
                    dec=dec,
                    mjd=mjd,
                    jd=x.get("jd", ""),
                    estimate_kms=v if abs(v) < 5000 else "",
                    error_kms=err if err > 0 and err < 500 else "",
                    snr=snr,
                    flags=flag,
                    alternate_kms=other,
                    admit=usable,
                    comment=comment
                )
            )
    save("results/sdss.csv", out)
    save("results/sdss_queries.csv", qs)
    return out


def nightly(rr):
    by = defaultdict(list)
    for v in rr:
        if v["match"] != "field":
            by[(v["source_id"], v["origin"])].append(v)
    out = []
    for (sid, typ), data in sorted(by.items()):
        r = data[0]
        use = [a for a in data if a["admit"]]
        desc = dict(
            source_id=sid,
            name=r["name"],
            role=r["role"],
            origin=typ,
            n=len(data),
            isolated=sum(t["match"] == "isolated position" for t in data),
            clean=len(use),
            first_mjd=min(a["mjd"] for a in data),
            last_mjd=max(a["mjd"] for a in data),
            examples="|".join(str(a["identifier"]) for a in data[:3]),
        )
        # Quoted errors do not include the template, activity or zero point.
        if use:
            y = np.array([x["estimate_kms"] for x in use])
            s = np.array([x["error_kms"] for x in use])
            desc.update(
                median=np.median(y), min_clean=min(y), max_clean=max(y), median_formal=np.median(s)
            )
            for err in (0.25, 1.0):
                w = 1.0 / (s * s + err ** 2)
                q = ((y - np.average(y, weights=w)) ** 2) @ w
                if len(y) > 1:
                    desc["p_floor_" + str(err)] = chi2.sf(q, len(y) - 1)
        out.append(desc)
    save("results/sdss_summary.csv", out)


if __name__ == "__main__":
    nightly(extract())
