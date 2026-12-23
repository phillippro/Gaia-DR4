"""Prepare Gaia DR4 CCDs and Bedin et al. (2017) Table 7 for the orbit fit."""
from hashlib import sha256
from pathlib import Path
import re

import numpy as np
import pandas as pd
import requests

# Working labels follow the orientation of HST B minus A. Check both signs
# against a Gaia-only orbit before carrying them into a joint fit.
IDS = {"A": "5353626573566855040", "B": "5353626573563200384"}
HST_URL = "https://www.media.inaf.it/wp-content/uploads/2017/06/preprint_MEDIA-INAF.pdf"
HST_SHA = "9372b4cc2891324a301f92bd09f79c20239a5a9c64c99150549c7c032cd74476"
MAS = 3.6e6 * 180 / np.pi
YEAR = 365.25
EPOCH = 2017.5


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def hst_table(folder, offline):
    import fitz

    file = folder / "bedin2017.pdf"
    if not file.exists() and not offline:
        r = requests.get(HST_URL, timeout=(20, 120))
        r.raise_for_status()
        if sha256(r.content).hexdigest() != HST_SHA:
            raise ValueError("Check the new Bedin PDF against the published Table 7")
        file.write_bytes(r.content)
    if digest(file) != HST_SHA:
        raise ValueError("Unexpected Bedin PDF checksum")
    with fitz.open(file) as pdf:
        table = pdf[10].get_text().replace("−", "-")
    rows = re.findall(r"(?m)^(\d\d)\s+(201[456]\.\d{5})\s+(-\d+\.\d{3})\s+"
                      r"(-?\d+\.\d{3})\s+(0\.\d{3})$", table)
    if [int(row[0]) for row in rows] != list(range(1, 37)):
        raise ValueError("Could not extract all 36 Table 7 positions in order")
    data = pd.DataFrame(rows, columns=["id", "year", "east", "north", "sigma"]).astype(float)
    data["visit"] = np.r_[np.repeat(np.arange(12), 2), np.arange(12)]
    data["band"] = np.where(data.id <= 24, "F814W", "F606W")
    span = data.groupby("visit").year.agg(np.ptp)
    if (span * YEAR > 0.1).any():
        raise ValueError("Inconsistent visit times in HST table")
    return data


def hst_visits(table, band="F814W"):
    # Collapse within filter. Keep the RMS quoted error, without sqrt(n) gain.
    d = table[table.band == band].groupby("visit")
    pos = d[["year", "east", "north"]].mean()
    pos["sig"] = np.sqrt(d.sigma.apply(lambda x: np.mean(x**2)))
    frames = []
    for axis in ("east", "north"):
        frames.append(pd.DataFrame(dict(
            host="H", block="H" + pos.index.astype(str), year=pos.year, y=pos[axis],
            u=float(axis == "east"), v=float(axis == "north"), sig=pos.sig, pf=0.,
            axis=axis, band=band)))
    return pd.concat(frames, ignore_index=True)


def triad(ra, dec):
    a, d = np.deg2rad([ra, dec])
    ca, sa, cd, sd = np.cos(a), np.sin(a), np.cos(d), np.sin(d)
    return np.array([[-sa, ca, 0], [-ca*sd, -sa*sd, cd], [ca*cd, sa*cd, sd]])


def project(pa, source, origin):
    """Rotate each AL unit vector into a common local east/north plane."""
    a = np.deg2rad(pa)
    along = np.column_stack((np.sin(a), np.cos(a))) @ source[:2] @ origin.T
    # measured AL = dot(direction - source_reference, scan); source dot scan = 0
    return along[:, 0], along[:, 1], -MAS * along[:, 2]


def read_ccds(folder):
    frames = []
    origin = None
    for host, sid in IDS.items():
        epoch = pd.read_csv(folder / f"epoch_{sid}.csv", dtype={"source_id": str, "transit_id": str})
        c = pd.read_csv(folder / f"ccd_{sid}.csv", dtype={"transit": str})
        if set(epoch.source_id) != {sid} or epoch[["ra0", "dec0", "solution_id"]].nunique().ne(1).any():
            raise ValueError(f"Inconsistent source, tangent point or solution for {sid}")
        if c.duplicated(["transit", "ccd"]).any() or not c.transit.isin(epoch.transit_id).all():
            raise ValueError(f"Duplicate CCDs or unknown transits for {sid}")
        keys = ["transit_id", "obs_time_bary_corr", "multipeak", "blended", "g_mag",
                "g_class", "gates", "transit_proc_flags", "transit_acq_flags"]
        c = c.merge(epoch[keys], left_on="transit", right_on="transit_id", validate="many_to_one")
        for col in ("used", "multipeak", "blended"):
            if c[col].dtype != bool:
                raise ValueError(f"Invalid or missing {col} for {sid}")
        c["gate"] = [int(s.strip("()").split(",")[j]) for s, j in zip(c.gates, c.ccd)]
        c["source_id"], c["host"] = sid, host
        c["year"] = 2010 + (c.day + c.obs_time_bary_corr / 8.64e13) / YEAR
        frame = triad(epoch.ra0.iloc[0], epoch.dec0.iloc[0])
        if origin is None:
            origin = frame
        c["u"], c["v"], offset = project(c.pa, frame, origin)
        c["y"] = c.al + offset
        if not np.isfinite(c[["year", "u", "v", "y", "err", "pf"]]).all().all() or (c.err <= 0).any():
            raise ValueError("Invalid Gaia data or errors")
        frames.append(c.drop(columns=["transit_id", "gates"]))
    return pd.concat(frames, ignore_index=True)


def gaia_visits(ccds, clean=False):
    chosen = ccds.used.copy()
    if clean:
        chosen &= ~(ccds.blended | ccds.multipeak)
    groups = ccds[chosen].groupby(["host", "transit"])
    d = groups[["day", "year", "pa", "u", "v", "y", "pf", "err", "multipeak", "blended"]].median()
    d["n"] = groups.size()
    d = d[d.n >= 4].reset_index().rename(columns={"err": "sig"}).sort_values("day", ignore_index=True)
    # One common sign per simultaneous A/B visit in the wild bootstrap.
    # Retain all singletons. IDs of corresponding transits can differ.
    d["block"] = "G" + d.index.astype(str)
    for i in d.index[d.host == "A"]:
        delta = (d.pa - d.at[i, "pa"] + 180) % 360 - 180
        j = d.index[(d.host == "B") & ((d.day - d.at[i, "day"]).abs() <= 30/86400)
                    & (delta.abs() < .05)]
        if len(j) > 1 or (len(j) and d.at[j[0], "block"] != f"G{j[0]}"):
            raise ValueError("Ambiguous Gaia visit pairing")
        d.loc[j, "block"] = d.at[i, "block"]
    return d
