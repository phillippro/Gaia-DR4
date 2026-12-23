"""Replay real TESS sectors or fetch new sky positions, without using an orbital model.

Input: sector manifest or source_id,ra,dec[,sector]. Coordinates in ICRS degrees.
Output: one .csv.gz per star with BTJD, relative flux, fractional errors,
sector, exposure in days, and a target-light fraction. Do not rescale the data
by that fraction; apply it to the injected relative signal. QLP and PDCSAP
adopt unit nominal response; transfer to real photons is not guaranteed.
"""

import argparse
import concurrent.futures
import hashlib
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import ndtr
from scipy.stats import median_abs_deviation as mad

CUT = "https://mast.stsci.edu/tesscut/api/v0.1/"
REF = "https://raw.githubusercontent.com/HajimeKawahara/GaiaTessSLB/29c82790f55baf06913ce2782c82efc014ea5394/data/raw/lightcurves/"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"


def fetch(url, **params):
    for i in range(3):
        try:
            q = requests.get(url, params=params, timeout=100)
            q.raise_for_status()
            return q
        except requests.RequestException:
            if i >= 2:
                raise
            time.sleep(1 + i * 3)


def dilution(sid, grid, xx, yy, ra, dec):
    q = f"SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},0.03)) AND phot_g_mean_mag IS NOT NULL"
    resp = fetch(GAIA, REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)
    nb = pd.read_csv(io.StringIO(resp.text), dtype={"source_id": str})
    q = nb.source_id.to_numpy() == sid
    if q.sum() != 1:
        raise ValueError("Gaia target not identified")
    src = grid.all_world2pix(nb[["ra", "dec"]].to_numpy(), 0)
    col = nb.bp_rp.fillna(1.2).clip(-0.2, 3.5)
    mag = (
        nb.phot_g_mean_mag
        - 0.00522555 * col**3
        + 0.0891337 * col**2
        - 0.633923 * col
        + 0.0324473
    )
    dx, dy = xx - src[:, 0, None], yy - src[:, 1, None]

    def getfrac(s):
        def prf(d):
            return ndtr((d + 0.5) / s) - ndtr((d - 0.5) / s)

        flux = (prf(dx) * prf(dy)).sum(1) * 10 ** (-0.4 * (mag.to_numpy() - 12))
        return float(flux[q].sum() / flux.sum())

    return {
        "dilution": getfrac(0.80),
        "dilution063": getfrac(0.63),
        "dilution100": getfrac(1.0),
        "n_gaia": len(nb),
    }


def phot(hd, ra, dec, sid, sec, fixed):
    grid = WCS(hd[2].header)
    center = grid.all_world2pix([[ra, dec]], 0)[0]
    if not np.all(np.abs(center - 3) < 1.55):
        raise ValueError("target off-centre")
    d = hd[1].data
    t = d["TIME"].astype(float)
    f = d["FLUX"].astype(float)
    if hd[1].header.get("BJDREFI", 2457000) != 2457000:
        raise ValueError("unexpected epoch")
    mask = (d["QUALITY"] == 0) & np.isfinite(t)
    f, t = f[mask], t[mask]
    y, x = np.indices(f.shape[1:])
    radius = np.hypot(x - center[0], y - center[1])
    ap = np.argsort(radius.ravel())[:5]
    ref = np.nanmedian(f, axis=0)
    sky = (radius > 2.1) & (ref < np.nanmedian(ref))
    if sky.sum() < 5:
        raise ValueError("too few sky pixels")
    bg = np.nanmedian(f[:, sky], axis=1)
    raw = f.reshape(len(t), -1)[:, ap].sum(1) - 5 * bg
    use = np.isfinite(raw) & (raw > 0)
    raw = raw[use]
    t = t[use]
    if len(t) < 60 or use.mean() < 0.7:
        raise ValueError("low flux or incomplete")
    baseline = np.median(raw)
    norm = raw / baseline
    width = (1800 if sec <= 26 else 600 if sec <= 55 else 200) / 86400
    idx = np.diff(t) < 1.5 * width
    err = mad(np.diff(norm)[idx], scale="normal") / np.sqrt(2)
    if not np.isfinite(err) or err <= 0:
        raise ValueError("no robust errors")
    f0 = f.reshape(len(use), -1)[use][:, ap] - bg[use, None]
    cx = f0 @ x.ravel()[ap] / raw
    cy = f0 @ y.ravel()[ap] / raw
    crowd = fixed or dilution(sid, grid, x.ravel()[ap], y.ravel()[ap], ra, dec)
    data = pd.DataFrame(
        {
            "t": t,
            "flux": norm,
            "err": err,
            "sector": sec,
            "texp": width,
            "dilution": crowd.get("dilution", np.nan),
            "cx": cx,
            "cy": cy,
            "bkg": bg[use],
        }
    )
    return data, dict(
        source_id=sid,
        sector=sec,
        t_min=t.min(),
        t_max=t.max(),
        n=len(t),
        n_all=len(d),
        texp=width,
        raw_rate=baseline,
        scatter=err,
        method="TESSCut5",
        **crowd,
    )


def pipeline(r):
    fn = r["filename"]
    if Path(fn).name != fn:
        raise ValueError("unexpected product name")
    if r["method"] == "QLP_SAP":
        tic = int(r["tic"])
        sec = int(r["sector"])
        p = f"{tic:016d}"
        parts = "/".join(p[i : i + 4] for i in range(0, 16, 4))
        u = f"https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/s{sec:04d}/{parts}/{fn}"
    else:
        u = REF + fn
    b = fetch(u).content
    if (
        pd.notna(r.get("fits_sha256"))
        and hashlib.sha256(b).hexdigest() != r["fits_sha256"]
    ):
        raise ValueError("changed FITS file")
    with fits.open(io.BytesIO(b)) as hd:
        tic = hd[0].header["TICID"]
        sid = r["source_id"]
        sec = int(hd[0].header["SECTOR"])
        if (tic, sec) != (int(r["tic"]), int(r["sector"])):
            raise ValueError("TIC or sector mismatch")
        d = hd[1].data
        h = hd[1].header
        if h["BJDREFI"] != 2457000:
            raise ValueError("unexpected epoch")
        pdcsap = "PDCSAP_FLUX" in d.names
        col = "PDCSAP_FLUX" if pdcsap else "SAP_FLUX"
        raw = d[col].astype(float)
        t = d["TIME"].astype(float)
        e = d["PDCSAP_FLUX_ERR"].astype(float) if pdcsap else np.ones_like(t)
        ok = (
            np.isfinite(raw)
            & np.isfinite(t)
            & np.isfinite(e)
            & (e > 0)
            & (raw > 0)
            & (d["QUALITY"] == 0)
        )
        t = t[ok]
        raw = raw[ok]
        e = e[ok]
        baseline = np.median(raw)
        norm = raw / baseline
        width = h["TIMEDEL"]
        scatter = mad(
            np.diff(norm)[np.diff(t) < 1.5 * width], scale="normal"
        ) / np.sqrt(2)
        sigma = e / baseline if pdcsap else np.full_like(e, scatter)
        data = pd.DataFrame(
            {
                "t": t,
                "flux": norm,
                "err": sigma,
                "sector": sec,
                "texp": width,
                "dilution": 1.0,
            }
        )
        meta = {
            "source_id": sid,
            "sector": sec,
            "t_min": t.min(),
            "t_max": t.max(),
            "n": len(t),
            "n_all": len(d),
            "texp": width,
            "raw_rate": baseline,
            "scatter": scatter,
            "method": col,
            "filename": fn,
            "crowdsap": h.get("CROWDSAP"),
            "dilution": 1.0,
            "tic": int(tic),
        }
        meta["method"] = r["method"]
        return data, meta


def one(r):
    sid = r["source_id"]
    sec = int(r["sector"])
    if r.get("method", "TESSCut5") == "TESSCut5":
        ra, dec = round(float(r["ra"]), 7), round(float(r["dec"]), 7)
        z = zipfile.ZipFile(
            io.BytesIO(
                fetch(
                    CUT + "astrocut", ra=ra, dec=dec, x=7, y=7, units="px", sector=sec
                ).content
            )
        )
        b = z.read(next(n for n in z.namelist() if n.endswith(".fits")))
        fixed = {
            k: r[k]
            for k in ["dilution", "dilution063", "dilution100", "n_gaia"]
            if pd.notna(r.get(k))
        }
        with fits.open(io.BytesIO(b), memmap=False) as hd:
            data, meta = phot(
                hd, ra, dec, sid, sec, fixed if "dilution" in fixed else None
            )
        dig = hashlib.sha256(
            data[["t", "flux"]].to_numpy(dtype="<f8").tobytes()
        ).hexdigest()
        meta["flux_sha256"] = dig
        if pd.notna(r.get("flux_sha256")) and r["flux_sha256"] != dig:
            raise ValueError("changed cutout photometry")
        data = pd.read_csv(io.StringIO(data.to_csv(index=False, float_format="%.11g")))
        data["texp"] = meta["texp"]
        data["dilution"] = meta["dilution"]
    else:
        data, meta = pipeline(r)
    if pd.notna(r.get("n")) and len(data) != int(r["n"]):
        raise ValueError("cadence count changed")
    return data, meta


def grouped(g):
    sid = g.iloc[0].source_id
    frames = []
    records = []
    failures = []
    if "sector" not in g:
        row = g.iloc[0].to_dict()
        try:
            sectors = fetch(CUT + "sector", ra=row["ra"], dec=row["dec"]).json()[
                "results"
            ]
            rows = [
                dict(row, sector=int(s["sector"]))
                for s in sectors
                if int(s["sector"]) <= 111 or int(s["sector"]) == 1751
            ]
            if not rows:
                raise ValueError("no TESS coverage in S1–111")
        except (
            OSError,
            KeyError,
            ValueError,
            zipfile.BadZipFile,
            StopIteration,
        ) as exc:
            return sid, None, [], [{"source_id": sid, "message": str(exc)[:240]}]
    else:
        rows = g.to_dict("records")
    for r in rows:
        try:
            df, meta = one(r)
            frames.append(df)
            records.append(meta)
        except (
            OSError,
            KeyError,
            ValueError,
            zipfile.BadZipFile,
            StopIteration,
        ) as exc:
            failures.append(
                {"source_id": sid, "sector": r.get("sector"), "message": str(exc)[:240]}
            )
    lc = pd.concat(frames, ignore_index=True).sort_values("t") if frames else None
    if lc is not None and lc.t.duplicated().any():
        raise ValueError(f"duplicate timestamps for {sid}")
    return sid, lc, records, failures


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--out", type=Path, default=Path("tess"))
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--source", help="Limit to a single Gaia source ID")
    a = p.parse_args()
    rows = pd.read_csv(a.input, dtype={"source_id": str})
    if a.source:
        rows = rows[rows.source_id == a.source]
    if rows.empty:
        raise ValueError("no targets")
    if rows.duplicated(
        ["source_id", "sector"] if "sector" in rows else ["source_id"]
    ).any():
        raise ValueError("duplicate target or sector")
    dest = a.out / "lightcurves"
    dest.mkdir(parents=True, exist_ok=True)
    rec = []
    bad = []
    with concurrent.futures.ThreadPoolExecutor(a.workers) as pool:
        for sid, lc, meta, errors in pool.map(
            grouped, (g for _, g in rows.groupby("source_id", sort=False))
        ):
            rec.extend(meta)
            bad.extend(errors)
            if lc is not None:
                lc.to_csv(
                    dest / f"{sid}.csv.gz",
                    index=False,
                    float_format="%.12g",
                    compression={"method": "gzip", "compresslevel": 1},
                )
            print(sid, len(meta), "sectors", len(errors), "failures", flush=True)
    pd.DataFrame(rec).to_csv(a.out / "meta.csv", index=False)
    pd.DataFrame(bad, columns=["source_id", "sector", "message"]).to_csv(
        a.out / "failures.csv", index=False
    )
    if bad:
        raise SystemExit(
            "Incomplete run. See failures.csv before combining any results."
        )


if __name__ == "__main__":
    main()
