"""Compare each Cui et al. Table S1 orbit to both catalogues. No data pooling."""
import argparse
from hashlib import sha256
import io
from pathlib import Path
import re
import tarfile

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from audit import INPUT, OUTPUT, write, require
from baseline_inputs import HGCA_HASH, RAD, unit, velocity_position
from release import RELEASE
from volume_catalogue import sample_frame

BASE = INPUT / "cui"
BD = "709b2332a409dce3c0e2cb36e36ea5e56ec4f4a856a8675e550976e6e352061d"
GROUPS = ((5, 10), (10, 20), (5, 20))
RANGES = ((2, 5), (5, 20))
CHOICES = ("openorbit", "unflagged", "gaia", "gaia5")


def catalogue(path):
    # Read just the published numbers. No TeX command is executed.
    with tarfile.open(path, "r:*") as t:
        content = t.extractfile("BDdesert.tex").read()
    require(sha256(content).hexdigest() == BD, "Changed Cui source")
    s = content.decode().split(r"\caption{Catalog of companions}")[1].split(r"\end{longtable}")[0]
    rows = []
    for line in s.splitlines():
        if not line.startswith(("HD", "HIP")):
            continue
        values = line.split("&")
        require(len(values) == 10, "Wrong S1 columns")
        row = dict(
            orbit=len(rows) + 1, host=values[0].strip(), ra=float(values[1]), dec=float(values[2])
        )
        for key, data in zip(("mass", "q", "e", "au", "years"), values[3:8]):
            a, b, c = map(float, re.findall(r"[+-]?\d+\.?\d*(?:E[+-]?\d+)?", data))
            require(c <= 0 <= b, "Unexpected uncertainty")
            row.update({key: a, key + "_lo": a + c, key + "_hi": a + b})
        rows.append(row)
    d = pd.DataFrame(rows)
    require(len(d) == 55 and d.host.nunique() == 54, "Changed S1 census")
    return d


def hgca(d, path):
    from astropy.io import fits

    require(sha256(path.read_bytes()).hexdigest() == HGCA_HASH, "Changed HGCA file")
    a = fits.getdata(path, 1)
    keys = "hip_id gaia_source_id gaia_ra gaia_dec epoch_ra_gaia epoch_dec_gaia pmra_gaia pmdec_gaia parallax_gaia"
    g = pd.DataFrame(
        {k: np.asarray(a[k], dtype="int64" if k.endswith("id") else float) for k in keys.split()}
    )
    h = d.drop_duplicates("host").reset_index(drop=True)
    sep, j = cKDTree(unit(g.gaia_ra, g.gaia_dec)).query(unit(h.ra, h.dec), k=2)
    r = g.iloc[j[:, 0]].reset_index(drop=True)
    r["host"] = h.host
    r["arcsec"] = sep[:, 0] * RAD
    r["other_hip"] = g.hip_id.values[j[:, 1]]
    r["second_arcsec"] = sep[:, 1] * RAD
    return r


def refresh(archive, original, tables, fetch=False):
    d = catalogue(archive)
    g = hgca(d, original)
    queries = pd.read_table(BASE / "adql.tsv")
    if fetch:
        from download_dr4 import ESA, reply
        from urllib.parse import urlencode

        tables.mkdir(parents=True, exist_ok=True)
        for r in queries.itertuples():
            path = tables / r.file
            if not path.exists():
                q = urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=r.adql))
                buf = reply(ESA + "?" + q)
                require(buf.startswith((b"source_id,", b"hip,hd")), "Not a Gaia response")
                path.write_bytes(buf)
    checks = []
    for r in queries.itertuples():
        raw = (tables / r.file).read_bytes()
        n = len(pd.read_csv(io.BytesIO(raw)))
        checks.append(dict(file=r.file, rows=n, sha256=sha256(raw).hexdigest()))
        if tables.resolve() != BASE.resolve():
            (BASE / r.file).write_bytes(raw)
    write(checks, "checks", BASE)
    # Preserve all digits for the propagated positions and the parallax check.
    g.to_csv(BASE / "hipparcos.tsv", index=False, sep="\t")
    write(d, "companions", BASE)


def inputs():
    d = pd.read_table(BASE / "companions.tsv")
    h = pd.read_table(BASE / "hipparcos.tsv", float_precision="round_trip")
    require(
        len(d) == 55 and len(h) == h.hip_id.nunique() == h.host.nunique() == 54, "Host mismatch"
    )
    require((h.arcsec < 30).all() and (h.second_arcsec > 90).all(), "Uncertain positional match")
    for name, idx in zip(h.host, h.hip_id):
        if name.startswith("HIP"):
            require(name == "HIP" + str(idx), "Incorrect Hipparcos ID")
    t = pd.read_table(BASE / "checks.tsv")
    require(t.file.equals(pd.read_table(BASE / "adql.tsv").file), "Query list changed")
    tables = []
    for r in t.itertuples():
        raw = (BASE / r.file).read_bytes()
        require(sha256(raw).hexdigest() == r.sha256, "Changed Gaia response")
        data = pd.read_csv(
            io.BytesIO(raw), dtype={"source_id": "int64"}, float_precision="round_trip"
        )
        require(len(data) == r.rows, "Changed number of Gaia entries")
        tables.append(data)
    gaia, old, alternate, names = tables[4:]
    require(names.hip.is_unique, "Duplicate Hipparcos ID")
    h["hd"] = h.hip_id.map(names.set_index("hip").hd).astype("Int64")
    require(h.hip_id.isin(names.hip).all(), "No Hipparcos name match")
    for host, hd in zip(h.host, h.hd):
        if host.startswith("HD"):
            require(int(host[2:].rstrip("A")) == hd, "Mismatched HD identification")
    require(
        len(gaia) == gaia.source_id.nunique() == len(old) == 54 and old.source_id.is_unique,
        "Missing Gaia rows",
    )
    dr3 = old.set_index("source_id").loc[h.gaia_source_id]
    # The HGCA positions refer to different central epochs for the two coordinates.
    dr3ra = h.gaia_ra + (2016.0 - h.epoch_ra_gaia) * h.pmra_gaia / (
        3.6e6 * np.cos(np.deg2rad(h.gaia_dec))
    )
    dr3dec = h.gaia_dec + (2016.0 - h.epoch_dec_gaia) * h.pmdec_gaia / 3.6e6
    h["dr3_mas"] = (
        1000.0 * RAD * np.linalg.norm(unit(dr3ra, dr3dec) - unit(dr3.ra, dr3.dec), axis=1)
    )
    require((h.dr3_mas < 1.0).all(), "Check identity at the DR3 reference epoch")
    sep, j = cKDTree(unit(gaia.ra, gaia.dec)).query(velocity_position(h))
    require((sep * RAD < 1.0).all() and len(np.unique(j)) == len(h), "Uncertain DR4 position match")
    h["dr4_arcsec"] = sep * RAD
    h["source_id"] = gaia.source_id.to_numpy()[j]
    change = h.source_id.ne(h.gaia_source_id)
    # Close neighbours can have unusable Gaia solutions. Check the whole 1.08 arcsec cone.
    distances, ix = cKDTree(unit(alternate.ra, alternate.dec)).query(
        velocity_position(h[change]), k=2
    )
    np.testing.assert_array_equal(
        alternate.source_id.to_numpy()[ix[:, 0]], h.loc[change, "source_id"]
    )
    require(
        (distances[:, 0] * RAD < 0.1).all() and (distances[:, 1] * RAD > 0.5).all(),
        "Inspect competing DR4 solutions",
    )
    h["neighbour_within_1as"] = False
    h.loc[change, "neighbour_within_1as"] = distances[:, 1] * RAD < 1.0
    h["cone_searched"] = change
    h["changed_id"] = change
    h["g_dr3"] = dr3.phot_g_mean_mag.to_numpy()
    h["g_dr4"] = gaia.phot_g_mean_mag.to_numpy()[j]
    h["g_shift"] = h.g_dr4 - h.g_dr3
    h["parallax_dr4"] = gaia.parallax.to_numpy()[j]
    h["pm_change_masyr"] = np.hypot(
        gaia.pmra.to_numpy()[j] - h.pmra_gaia, gaia.pmdec.to_numpy()[j] - h.pmdec_gaia
    )
    require(
        (h.loc[change, "pm_change_masyr"] < 10.0).all(), "Proper motions disagree for changed ID"
    )
    nss = pd.concat([a.assign(table=i) for i, a in enumerate(tables[:4])], ignore_index=True)
    require(
        nss.source_id.isin(h.source_id).all() and nss.period2.isna().all(),
        "Check multiple or unmatched Gaia orbits",
    )
    return d, h, nss


def match():
    d, h, nss = inputs()
    all_ids = pd.read_parquet(RELEASE / "source_ids.parquet", columns=["source_id"]).source_id
    oo = pd.read_parquet(
        RELEASE / "openorbit.parquet", columns=["source_id", "period_days", "flag_bits"]
    )
    oo = oo[oo.source_id.isin(h.source_id)]
    require(
        len(oo) == oo.source_id.nunique() == h.source_id.isin(all_ids).sum(),
        "Not all matched OpenOrbit entries are in the compact release",
    )
    full = sample_frame()[0].reset_index()
    h["eligible"] = h.source_id.isin(full.loc[full.eligible, "source_id"])
    h["nearby"] = h.source_id.isin(full.loc[full.eligible & full.selected, "source_id"])
    h = h.merge(oo, on="source_id", how="left", validate="one_to_one")
    h["flag_bits"] = h.flag_bits.astype("Int64")
    z = d.merge(h, on="host", how="inner", validate="many_to_one")
    require(len(z) == len(d), "Dropped companion")
    z["days"] = z.years * 365.25
    # Each row selects the nearest fractional period difference, including all published
    # alternatives in the specified set. Preserve unselected alternatives in the inputs.
    candidates = []
    oot = oo.rename(columns={"period_days": "period"})
    orbits = nss[nss.solution_type.str.startswith("Orbital")].copy()
    for label, q in zip(
        CHOICES, [oot, oot[oot.flag_bits == 0], orbits, orbits[orbits.significance >= 5]]
    ):
        p = z[["host", "source_id", "orbit", "days"]].merge(q, on="source_id", how="inner")
        require(p.period.notna().all() and p.period.gt(0.0).all(), "Invalid astrometric period")
        p["relative_error"] = abs(p.period / p.days - 1.0)
        p["pipeline"] = label
        candidates.append(p)
        a = (
            p.sort_values(["orbit", "relative_error", "period"])
            .drop_duplicates("orbit")
            .set_index("orbit")
        )
        z[label + "_days"] = z.orbit.map(a.period)
        z[label + "_err"] = z.orbit.map(a.relative_error)
        z[label + "_present"] = z[label + "_days"].notna()
        for frac in (5, 20):
            z[label + "_" + str(frac)] = z[label + "_err"].le(frac / 100.0)
            require(
                z.loc[z[label + "_" + str(frac)], ["host", label + "_days"]].duplicated().sum()
                == 0,
                "One Gaia orbit matched more than one reported period",
            )
    return z, pd.concat(candidates, ignore_index=True)


def subset(d, lo, hi, a, b, exact):
    if exact:
        return d[(d.mass_lo >= lo) & (d.mass_hi < hi) & (d.au_lo >= a) & (d.au_hi < b)]
    return d[(d.mass >= lo) & (d.mass < hi) & (d.au >= a) & (d.au < b)]


def summaries(d):
    counts = []
    contrasts = []
    for lo, hi in GROUPS:
        for exact in (False, True):
            rows = []
            for a, b in RANGES:
                v = subset(d, lo, hi, a, b, exact)
                rows.append(v)
                base = dict(
                    mass_low=lo,
                    mass_high=hi,
                    au_low=a,
                    au_high=b,
                    inside=exact,
                    n=len(v),
                    hosts=v.host.nunique(),
                    eligible=v.eligible.sum(),
                    nearby=v.nearby.sum(),
                    eccentricity=v.e.mean(),
                    period_min=v.years.min(),
                    period_max=v.years.max(),
                )
                for key in CHOICES:
                    counts.append(
                        dict(
                            **base,
                            sample=key,
                            present=v[key + "_present"].sum(),
                            within5=v[key + "_5"].sum(),
                            within20=v[key + "_20"].sum()
                        )
                    )
            x, y = rows
            if min(len(x), len(y)) < 2:
                continue
            diff = x.e.mean() - y.e.mean()
            delta = [
                x.loc[x.host != s, "e"].mean() - y.loc[y.host != s, "e"].mean()
                for s in set(x.host) | set(y.host)
            ]
            contrasts.append(
                dict(
                    mass_low=lo,
                    mass_high=hi,
                    inside=exact,
                    inner=len(x),
                    outer=len(y),
                    unique_stars=len(set(x.host) | set(y.host)),
                    inner_mean=x.e.mean(),
                    outer_mean=y.e.mean(),
                    contrast=diff,
                    omission_min=min(delta),
                    omission_max=max(delta),
                )
            )
    return counts, contrasts


def run(out):
    d, p = match()
    counts, contrast = summaries(d)
    write(d, "cui_orbits", out)
    write(p, "cui_alternatives", out)
    write(counts, "cui_counts", out)
    write(contrast, "cui_eccentricity", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--hgca", type=Path)
    parser.add_argument("--gaia", type=Path)
    parser.add_argument("--fetch", action="store_true")
    a = parser.parse_args()
    if any((a.archive, a.hgca, a.gaia, a.fetch)):
        if not all((a.archive, a.hgca, a.gaia)):
            parser.error("Rebuilding the inputs requires --archive, --hgca and --gaia.")
        refresh(a.archive, a.hgca, a.gaia, a.fetch)
    run(a.out)
