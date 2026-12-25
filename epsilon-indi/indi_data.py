"""Input checks, original profile replay and astrometry for epsilon Indi Ba/Bb."""
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import requests

IDS = {"Ba": "6412596012147286784", "Bb": "6412596012148550528"}
MAS = 180 * 3.6e6 / np.pi
PAPER = "https://arxiv.org/pdf/2205.08077"
PDF_SHA = "61a92c47691a1f2d90be6e9a667224984a5566eb6ffa3d228ee4d597575a9be2"
CATALOG = ("https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL"
           "&FORMAT=csv&QUERY=SELECT+%2A+FROM+gaiadr4.resolved_pair_orbit"
           "+WHERE+source_id+IN+%286412596012147286784%2C6412596012148550528%29")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def supplemental(folder, offline):
    """The resolved orbit is a comparison only. Never put it in the fit."""
    import fitz

    sources = {"chen2022.pdf": PAPER, "resolved.csv": CATALOG}
    provenance = {}
    for name, url in sources.items():
        path = folder / name
        if not path.exists() and not offline:
            r = requests.get(url, timeout=(20, 180))
            r.raise_for_status()
            if not r.content or r.content.lstrip().startswith(b"<"):
                raise ValueError(f"Invalid response for {name}")
            path.write_bytes(r.content)
        provenance[name] = dict(url=url, sha256=sha(path))
    if sha(folder / "chen2022.pdf") != PDF_SHA:
        raise ValueError("Check the PDF version against Chen et al. Table 3")
    with fitz.open(folder / "chen2022.pdf") as doc:
        page = doc[7].get_text()
    values = re.findall(r"\b(20\d\d\.\d{3})\s+(0\.\d{5})\s+(0\.\d{5})\s+"
                        r"(\d{1,3}\.\d{3})\s+(0\.\d{3})\b", page)
    obs = pd.DataFrame(values, columns=["year", "rho", "srho", "pa", "spa"]).astype(float)
    if (len(obs) != 32 or not obs.year.is_monotonic_increasing or
            obs.year.iloc[[0, -1]].tolist() != [2004.730, 2013.431] or
            (obs[["rho", "srho", "spa"]] <= 0).any().any()):
        raise ValueError("Unexpected relative astrometry table")
    catalog = pd.read_csv(folder / "resolved.csv", dtype=str)
    if len(catalog) != 1 or catalog.iloc[0][["source_id", "source_id_secondary"]].tolist() != list(IDS.values()):
        raise ValueError("Unexpected resolved pair")
    for path in sorted((folder / "cache").glob("*.json")):
        if not path.name.startswith(("gaia-", *(f"epoch_{s}-" for s in IDS.values()))):
            continue
        metadata = json.loads(path.read_text())
        if metadata["sha256"] != sha(path.with_suffix("")):
            raise ValueError("Gaia cache integrity failure")
        provenance[path.stem] = metadata
    return obs, catalog.iloc[0], provenance


def triad(ra, dec):
    """ICRS east, north, radial unit vectors at a tangent point."""
    a, d = np.deg2rad([ra, dec])
    return np.array([[-np.sin(a), np.cos(a), 0],
                     [-np.cos(a)*np.sin(d), -np.sin(a)*np.sin(d), np.cos(d)],
                     [np.cos(a)*np.cos(d), np.sin(a)*np.cos(d), np.sin(d)]])


def project(pa, frame, origin):
    angle = np.deg2rad(pa)
    # Local AL dot (star - local origin) = AL dot star. Remove the offset
    # of the common reference and keep both projected axes for every CCD.
    direction = np.column_stack([np.sin(angle), np.cos(angle)]) @ frame[:2] @ origin.T
    return direction[:, 0], direction[:, 1], -MAS * direction[:, 2]


def read_gaia(folder):
    all_ccd, frames = [], {}
    for host, sid in IDS.items():
        epoch = pd.read_csv(folder / f"epoch_{sid}.csv", dtype={"transit_id": str, "source_id": str})
        c = pd.read_csv(folder / f"ccd_{sid}.csv", dtype={"transit": str})
        if (set(epoch.source_id) != {sid} or epoch.transit_id.duplicated().any()
                or epoch[["ra0", "dec0", "solution_id"]].nunique().ne(1).any()
                or c.duplicated(["transit", "ccd"]).any() or not c.transit.isin(epoch.transit_id).all()):
            raise ValueError(f"Check source, reference point and CCD IDs for {host}")
        keys = ["transit_id", "blended", "multipeak", "obs_time_bary_corr", "gates"]
        c = c.merge(epoch[keys], left_on="transit", right_on="transit_id", validate="many_to_one")
        if any(c[k].dtype != bool for k in ("used", "blended", "multipeak")):
            raise ValueError("Missing or ambiguous astrometric flags")
        c["gate"] = [int(g.strip("()").split(",")[j]) for g, j in zip(c.gates, c.ccd)]
        c["host"] = host
        c["year"] = 2010 + (c.day + c.obs_time_bary_corr / 8.64e13) / 365.25
        frames[host] = triad(epoch.ra0.iloc[0], epoch.dec0.iloc[0])
        c["u"], c["v"], offset = project(c.pa, frames[host], frames["Ba"])
        c["y"] = c.al + offset
        if not np.isfinite(c[["year", "u", "v", "y", "err", "pf"]]).all().all() or (c.err <= 0).any():
            raise ValueError("Invalid centroid")
        all_ccd.append(c.drop(columns=["gates", "transit_id"]))
    return pd.concat(all_ccd, ignore_index=True)


def visits(ccd, single=True):
    keep = ccd.used & ~ccd.blended
    if single:
        keep &= ~ccd.multipeak
    g = ccd[keep].groupby(["host", "transit"])
    v = g[["day", "pa", "year", "u", "v", "pf", "y", "err"]].median()
    v["n"] = g.size()
    v["multipeak"] = g.multipeak.any()
    v = v[v.n >= 3].sort_values("day").reset_index().rename(columns={"err": "sig"})
    v["pair"] = np.arange(len(v))
    for i in v.index[v.host == "Ba"]:
        delta = (v.pa - v.at[i, "pa"] + 180) % 360 - 180
        j = v.index[(v.host == "Bb") & ((v.day - v.at[i, "day"]).abs() <= 30/86400)
                    & (delta.abs() < .05)]
        if len(j) > 1 or (len(j) == 1 and v.at[j[0], "pair"] != j[0]):
            raise ValueError("Ambiguous visit pair")
        if len(j):
            v.at[j[0], "pair"] = i
    v["paired"] = v.pair.duplicated(False)
    v["season"] = np.floor(v.year).astype(int)
    return v


def replay(folder, ccd):
    """Keep archive.py's statistic unchanged while varying flags and curvature."""
    h = pd.read_csv(folder / "paired.csv", dtype={"transit_a": str, "transit_b": str})
    for host, suffix in zip(IDS, ["a", "b"]):
        flags = ccd[ccd.host == host].groupby("transit")[["blended", "multipeak"]].first()
        for key in flags:
            h[key + suffix] = flags.loc[h["transit_" + suffix], key].to_numpy()
    h["blend"] = h.blendeda | h.blendedb
    h["multi"] = h.multipeaka | h.multipeakb
    h["agis"] = (h.used_a >= 3) & (h.used_b >= 3)
    subsets = {"all": h, "agis": h[h.agis], "single": h[h.agis & ~h.blend & ~h.multi]}
    original = pd.read_csv(folder / "scan_profile.csv")
    profiles = []
    for key, d in subsets.items():
        t = (d.day - d.day.mean()) / 365.25
        u, v = np.sin(np.deg2rad(d.pa_a)), np.cos(np.deg2rad(d.pa_a))
        a, b, sa, sb = d[["al_a", "al_b", "sig_a", "sig_b"]].to_numpy().T
        for accel in (True, False):
            columns = [u, v, t*u, t*v] + ([t*t*u, t*t*v] if accel else []) + [d.pf_a]
            X = np.column_stack(columns)
            scores = []
            for q in original.q:
                y = (a + q*b) / (1 + q)
                s = np.hypot(sa, q*sb) / (1 + q)
                beta = np.linalg.lstsq(X/s[:, None], y/s, rcond=None)[0]
                scores.append(np.sum(((y - X@beta)/s)**2 + 2*np.log(s)))
            if key == "all" and accel:
                np.testing.assert_allclose(scores, original.score, rtol=1e-9)
            profiles.append(pd.DataFrame(dict(sample=key, acceleration=accel, n=len(d),
                                              q=original.q, score=scores)))
    return h, pd.concat(profiles, ignore_index=True)
