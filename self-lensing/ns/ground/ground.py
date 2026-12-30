"""Independent ground photometry checks. Requires self-lensing/survey."""

from pathlib import Path
import hashlib
import json
import os
import sys
import time
from urllib.request import urlopen
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy import units as u, constants as const

BASE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("SL_ROOT", BASE.parents[1]))
CACHE = Path(os.environ.get("GROUND_CACHE", BASE / "cache"))
B1 = Path(os.environ.get("SL_B1", ROOT / "pair/results/posterior_B1.csv.gz"))
sys.path.insert(0, str(ROOT / "survey"))
from screen import targets
from orbit import samples, duration, dtime

TIC1, TIC5 = 1957170078000152064, 5583084926455785728
IDS = [
    TIC1,
    TIC5,
    3509006869451064064,
    4104688253242092416,
    3407262259600675200,
    2444717551210583296,
    2841562942994634240,
    4529790788923916032,
    1868634275003730176,
    514904254531254656,
    5996887295822366976,
]
V3 = "https://asassn-v3.ifa.hawaii.edu/v3/stars/"
ZTF = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
N_SIM = 5000


def get(name, url):
    path = CACHE / name
    ref = CACHE / (name + ".url")
    if not path.exists():
        if "--offline" in sys.argv:
            raise FileNotFoundError(path)
        time.sleep(3)
        with urlopen(url, timeout=210) as f:
            b = f.read()
        if b.lstrip()[:1] == b"<" or not b:
            raise ValueError(f"Bad response for {name}")
        path.write_bytes(b)
        ref.write_text(url)
    return path, ref.read_text().strip() if ref.exists() else url


def source(row, survey):
    sid = row.source_id
    status = dict(source_id=sid, survey=survey)
    if survey == "ASAS-SN":
        link, _ = get(f"v{sid}.json", V3 + f"gaia/dr4/{sid}")
        meta = json.loads(link.read_bytes())
        assert int(meta["source_id"]) == sid and len(meta["matches"]) == 1
        star = meta["matches"][0]
        assert star["quality"] == "unique" and star["sep_mas"] < 2000
        cat = star["star_id"]
        path, url = get(f"v{sid}.csv", V3 + f"{cat}/lc?format=csv")
        with path.open() as fh:
            info = dict(
                line[2:].strip().split(": ", 1)
                for line in fh
                if line.startswith(
                    ("# object:", "# release_id:", "# serve_id:", "# time:", "# live:")
                )
            )
        assert (
            int(json.loads(info["object"])["star_id"]) == cat
            and "bjd TDB" in info["time"]
        )
        status.update(
            star_id=str(cat),
            sep_arcsec=star["sep_mas"] / 1000,
            release=info["release_id"],
            serve_id=info["serve_id"],
            update=json.loads(info.get("live", "{}")).get("update_id", ""),
        )
    else:
        ra, dec = {
            TIC1: (333.67996742347401, 40.083394927192302),
            TIC5: (102.073638536218, -33.017874981497201),
        }.get(sid, (row.ra, row.dec))
        if sid in {4104688253242092416, 3407262259600675200, 514904254531254656}:
            ra, dec = f"{ra:.7f}", f"{dec:.7f}"
        path, url = get(
            f"ztf{sid}.csv",
            ZTF
            + f"?POS=CIRCLE+{ra}+{dec}+0.0008333333&BAD_CATFLAGS_MASK=32768&FORMAT=CSV",
        )
    d = pd.read_csv(path, comment="#")
    status.update(
        url=url, sha256=hashlib.sha256(path.read_bytes()).hexdigest(), n_returned=len(d)
    )
    if not len(d):
        return pd.DataFrame(), dict(status, n_clean=0)
    if survey == "ASAS-SN":
        d = d.loc[((d.quality & 0x617) == 0) & (d.flux_err > 0)].copy()
        d["grp"] = (
            d.band + "_" + d.field + "_" + d.camera + "_" + d.aperture.astype(str)
        )
        d["t"] = d.bjd - 2457000
        d["f"], d["e"] = d.flux, d.flux_err
        d = d.sort_values("e").drop_duplicates(["camera", "bjd", "image_num"])
    else:
        obj = d.groupby("oid")[["ra", "dec"]].median()
        offset = (
            SkyCoord(obj.ra.to_numpy() * u.deg, obj.dec.to_numpy() * u.deg)
            .separation(SkyCoord(row.ra * u.deg, row.dec * u.deg))
            .arcsec
        )
        use = obj.index[offset < 1.5]
        status["sep_arcsec"] = max(offset[offset < 1.5], default=np.nan)
        status["oid"] = " ".join(map(str, use))
        d = d[
            (d.catflags == 0) & (d.magerr > 0) & (d.magerr < 0.2) & d.oid.isin(use)
        ].copy()
        d = d.sort_values("magerr").drop_duplicates(["expid", "filtercode"])
        d["grp"], d["band"] = d.oid.astype(str), d.filtercode
        hjd = Time(d.hjd.to_numpy(), format="jd", scale="utc")
        unit = SkyCoord(row.ra * u.deg, row.dec * u.deg).cartesian.xyz
        correction = (unit @ get_body_barycentric("sun", hjd).xyz / const.c).to_value(
            u.d
        )
        d["t"] = hjd.tdb.jd + correction - 2457000
        d["f"] = 10 ** (-0.4 * (d.mag - 15))
        d["e"] = d.f * d.magerr * np.log(10) * 0.4
    d = d[np.isfinite(d.f + d.e + d.t) & (d.e > 0)]
    frames = []
    for key, g in d.groupby("grp"):
        med = np.median(g.f)
        if len(g) < 12 or med <= 0:
            continue
        y, err = (g.f / med - 1) * 1e6, g.e / med * 1e6
        scatter = 1.4826 * np.median(np.abs(y))
        sigma = np.maximum(err, scatter)
        keep = np.abs(y) < 7 * sigma
        h = g[["t", "grp", "band"]].copy()
        h["y"], h["sigma"] = y, sigma
        if survey == "ASAS-SN":
            h["quality"] = g.quality
            h["camera"] = g.camera
            h["image_num"] = g.image_num
            h["field"] = g.field
        frames.append(h[keep])
    z = pd.concat(frames).sort_values("t") if frames else pd.DataFrame()
    if len(z):
        z["survey"] = survey
        status.update(
            first_btjd=z.t.min(),
            last_btjd=z.t.max(),
            band_counts=" ".join(f"{k}={n}" for k, n in z.band.value_counts().items()),
            median_noise_ppm=np.median(z.sigma),
        )
    return z, dict(status, n_clean=len(z))


def orbits(row):
    if row.source_id == TIC5:
        b = pd.read_csv(B1)
        assert (b.D_h > 0).all() and (abs(b.b) < 1).all()
        x = np.zeros((len(b), 8))
        x[:, 0] = b.P
        x[:, 1] = b.tc
        x[:, 2] = abs(b.b)
        x[:, 3] = b.D_h / 48 / np.sqrt(1 - b.b**2)
        return x, "B1_conditional"
    x = samples(row, 30000 if row.source_id == TIC1 else 32768)
    return x[x[:, 2] < 1], "joint_unweighted" if row.source_id == TIC1 else row.origin


def overlap(x, t):
    """Posterior mean box template via intervals, validated on a subset against nearest-cycle times."""
    assert np.all(np.diff(t) >= 0) and len(x)
    width = duration(x) / 2
    p, tc = x[:, 0], x[:, 1]
    hit = np.zeros(len(t), int)
    n_events = np.empty(len(x), int)
    for start in range(0, len(x), 512):
        sl = slice(start, start + 512)
        mn = np.floor((t.min() - tc[sl]) / p[sl]).astype(int)
        count = int(np.ceil(np.ptp(t) / min(p[sl]))) + 3
        tt = tc[sl, None] + p[sl, None] * (mn[:, None] + np.arange(count))
        lo = np.searchsorted(t, tt - width[sl, None], side="right")
        hi = np.searchsorted(t, tt + width[sl, None], side="left")
        hit += np.cumsum(
            np.bincount(lo.ravel(), minlength=len(t) + 1)
            - np.bincount(hi.ravel(), minlength=len(t) + 1)
        )[:-1]
        n_events[sl] = (hi > lo).sum(1)
    idx = np.arange(0, len(t), max(1, len(t) // 16))
    assert np.array_equal(hit[idx], (abs(dtime(x, t[idx])) < width[:, None]).sum(0))
    return hit / len(x), n_events


def diagnostics(z, x, sid, label):
    z = z.sort_values("t").reset_index(drop=True)
    t = z.t.to_numpy()
    h, n_events = overlap(x, t)
    w = 1 / z.sigma.to_numpy() ** 2
    group = pd.factorize(z.grp)[0]
    night = pd.factorize(z.survey + "_" + np.floor(t).astype(int).astype(str))[0]

    def residual(v):
        return (
            v
            - (np.bincount(group, weights=w * v) / np.bincount(group, weights=w))[group]
        )

    y = residual(z.y.to_numpy())
    v = residual(h)
    norm = w @ (v * v)
    report = dict(
        source_id=sid,
        curve=label,
        n=len(z),
        n_cross_draws=len(x),
        p_one_event=(n_events > 0).mean(),
        p_two_events=(n_events > 1).mean(),
        expected_hits=h.sum(),
        n_p50=(h >= 0.50).sum(),
        n_p10=(h >= 0.1).sum(),
        p_max=h.max(),
        t_best_btjd=t[np.argmax(h)],
        median_noise_ppm=z.sigma.median(),
    )
    if norm <= 1.0e-20:
        return report
    coeff = w * v / norm
    blocks = np.bincount(night, weights=coeff * y)
    amp = blocks.sum()
    noise = np.linalg.norm(blocks)
    rng = np.random.default_rng(sid)

    def null(n):
        return np.concatenate(
            [
                (
                    2
                    * rng.integers(
                        2, size=(min(200, n - i), len(blocks)), dtype=np.int8
                    )
                    - 1
                )
                @ blocks
                for i in range(0, n, 200)
            ]
        )

    fake = null(N_SIM)
    limit = np.quantile(fake, 0.99)
    independent = null(N_SIM)
    random_x = x[rng.integers(len(x), size=N_SIM)]
    strength = np.concatenate(
        [
            (abs(dtime(u, t)) < duration(u)[:, None] / 2) @ coeff
            for u in np.array_split(random_x, 50)
        ]
    )
    report.update(
        A_ppm=amp,
        night_null_scale_ppm=noise,
        night_z=amp / noise,
        p_bright_local=(1 + np.count_nonzero(fake >= amp)) / (1 + N_SIM),
        threshold_ppm=limit,
        heldout_FPR=(independent > limit).mean(),
        recovery_1k=((independent + 1e3 * strength) > limit).mean(),
        recovery_5k=((independent + 5e3 * strength) > limit).mean(),
        recovery_10k=((independent + 1e4 * strength) > limit).mean(),
    )
    return report


def main():
    CACHE.mkdir(exist_ok=True, parents=True)
    catalogue = targets()
    sel = catalogue[
        catalogue.source_id.isin(IDS) & catalogue.m2.between(1.2, 2.5)
    ].drop_duplicates("source_id")
    assert set(sel.source_id) == set(IDS)
    counts, stats = [], []
    for row in sel.itertuples():
        sid = row.source_id
        x, origin = orbits(row)
        ground = []
        for survey in ["ASAS-SN", "ZTF"]:
            try:
                z, meta = source(row, survey)
            except FileNotFoundError as exc:
                if "--allow-missing" not in sys.argv:
                    raise
                print("unavailable", exc, flush=True)
                counts.append(dict(source_id=sid, survey=survey, n_clean=None))
                continue
            counts.append(meta)
            if len(z):
                ground.append(z)
                stats.append(dict(diagnostics(z, x, sid, survey), ephemeris=origin))
        if ground:
            if len(ground) > 1:
                stats.append(
                    dict(
                        diagnostics(pd.concat(ground), x, sid, "combined"),
                        ephemeris=origin,
                    )
                )
            else:
                stats.append(dict(stats[-1], curve="combined"))
            print(sid, origin, stats[-1]["n"], stats[-1].get("night_z"), flush=True)
    pd.DataFrame(counts).to_csv(
        BASE / "photometry.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(stats).to_csv(BASE / "check.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
