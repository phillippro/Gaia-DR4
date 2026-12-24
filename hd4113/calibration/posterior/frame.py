"""Local Hipparcos-2 to Gaia DR4 tie from neighbouring stars, excluding HIP 3391."""
import hashlib
from pathlib import Path
import numpy as np
from urllib.parse import urlencode

SQL = """SELECT TOP 12000 h.hip,h.ra AS hra,h.dec AS hdec,h.pm_ra AS he,h.pm_de AS hn,h.plx AS hp,h.e_ra_rad AS err_e,h.e_de_rad AS err_n,h.e_pm_ra AS err_pe,h.e_pm_de AS err_pn,g.source_id,g.ra,g.dec,g.pmra,g.pmdec,g.pmra_error,g.pmdec_error,g.parallax,g.ref_epoch,g.ruwe,g.phot_g_mean_mag AS mag,g.bp_rp,g.radial_velocity FROM public.hipparcos_newreduction AS h JOIN gaiadr3.hipparcos2_best_neighbour AS x ON h.hip=x.original_ext_source_id JOIN gaiadr4.gaia_source AS g ON x.source_id=g.source_id WHERE h.sn=5 AND h.nc=1 AND h.f2<2 AND h.hip<>3391 AND g.ruwe<1.2 AND g.phot_g_mean_mag BETWEEN 6 AND 9.5 AND 1=CONTAINS(POINT('ICRS',h.ra,h.dec),CIRCLE('ICRS',10.8028,-37.9832,22))"""
URL = "https://gea.esac.esa.int/tap-server/tap/sync?" + urlencode(
    dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=SQL)
)
MAS = 180 / np.pi * 3.6e6
# Radial velocity (km/s) times parallax (mas) to fractional distance change per year.
PERSPECTIVE = 365.25 * 86400 / 149597870.7 / MAS


def tangent(ra, dec, ra0, dec0, pe, pn):
    a, d, b, f = np.deg2rad(ra), np.deg2rad(dec), np.deg2rad(ra0), np.deg2rad(dec0)
    co, si = np.cos(a - b), np.sin(a - b)
    x = np.cos(d) * si
    y = np.cos(f) * np.sin(d) - np.sin(f) * np.cos(d) * co
    z = np.cos(f) * np.cos(d) * co + np.sin(f) * np.sin(d)
    return (
        x / z * MAS,
        y / z * MAS,
        pe * co - pn * np.sin(d) * si,
        pe * np.sin(f) * si + pn * (np.cos(f) * np.cos(d) + np.sin(f) * np.sin(d) * co),
    )


def sample(path):
    d = np.genfromtxt(path, names=True, delimiter=",", encoding="utf8")
    assert len(d) < 12000 and 3391 not in d["hip"]
    east, north, pe, pn = tangent(d["hra"], d["hdec"], d["ra"], d["dec"], d["he"], d["hn"])
    t = d["ref_epoch"] - 1991.25
    k = np.nan_to_num(d["radial_velocity"]) * d["parallax"] * PERSPECTIVE
    x = np.column_stack(
        [
            east + t * d["pmra"] / (1 - k * t),
            north + t * d["pmdec"] / (1 - k * t),
            pe - d["pmra"] / (1 - k * t) ** 2,
            pn - d["pmdec"] / (1 - k * t) ** 2,
            d["hp"] - d["parallax"],
        ]
    )
    a, b = tangent(d["ra"], d["dec"], 10.8028, -37.9832, 0, 0)[:2]
    dist = np.rad2deg(np.arctan(np.hypot(a, b) / MAS))
    keep = (
        (np.hypot(east + d["pmra"] * t, north + d["pmdec"] * t) < 50)
        & (np.hypot(pe - d["pmra"], pn - d["pmdec"]) < 8)
        & (abs(x[:, 4]) < 6)
        & (d["err_e"] < 2)
        & (d["err_n"] < 2)
        & np.all(np.isfinite(x), axis=1)
    )
    return x[keep], dist[keep], d["mag"][keep], d["bp_rp"][keep]


def solution(path):
    x, dist, mag, color = sample(path)
    subsets = [dist < 12, dist >= 12, mag < 7.74, mag >= 7.74, color < 0.85, color >= 0.85]
    med = np.median(x, axis=0)
    alt = np.array([np.median(x[cut], axis=0) for cut in subsets])
    rng = np.random.default_rng(3391)
    bootstrap = np.array(
        [np.median(x[rng.integers(len(x), size=len(x))], axis=0) for _ in range(500)]
    )
    # Adopt a floor above formal bootstrap uncertainty for local variations.
    sigma = np.maximum.reduce(
        [bootstrap.std(axis=0), abs(alt - med).max(axis=0), [0.25, 0.25, 0.10, 0.10, 0.10]]
    )
    return dict(
        n=int(len(x)),
        hip_minus_dr4=med.tolist(),
        sigma=sigma.tolist(),
        bootstrap_sigma=bootstrap.std(axis=0).tolist(),
        subsets=alt.tolist(),
        subset_n=[int(c.sum()) for c in subsets],
        sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    import json

    print(json.dumps(solution("../work/posterior/controls.csv"), indent=2))
