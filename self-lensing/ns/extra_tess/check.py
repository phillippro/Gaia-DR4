"""MAST QLP follow-up. Run after refit.py and update_colour.py from the chains parent directory.
Set SL_ROOT to the self-lensing directory and TESS_CACHE to override the scratch cache.
Only QUALITY=0 and positive finite detrended flux enter the search. No dilution correction.
"""

from pathlib import Path
import sys, os, hashlib, urllib.request, zipfile, io
import numpy as np
import pandas as pd
from astropy.io import fits

P = Path(__file__).resolve().parent
root = Path(os.getenv("SL_ROOT", P.parents[1]))
sys.path.insert(0, str(root / "survey"))
import signals
from orbit import duration, dtime
from signals import Series, meantrend, mad
from search import simulate

cache = Path(os.getenv("TESS_CACHE", "tess_cache"))
(cache / "tess").mkdir(parents=True, exist_ok=True)
inputs = {
    2828547783337411200: (88695286, [56, 83]),
    2080945469200565248: (185887546, [14, 15, 41, 54, 55, 75, 81, 82]),
    5664610032864516608: (418092669, [8, 35]),
}
out = []
for sid, (tic, sectors) in inputs.items():
    fpid = str(tic).zfill(16)
    chain = np.load(f"chains/{sid}.npz")
    x, n = chain["x"], int(chain["n"])
    prior = (
        pd.read_csv(P.parent / "results/joint_scan.csv").set_index("source_id").loc[sid]
    )
    assert len(x) == round(n * prior.p_cross)
    full = []
    for sec in sectors:
        rel = (
            f"qlp/s{sec:04d}/"
            + "/".join(fpid[j : j + 4] for j in range(0, 16, 4))
            + f"/hlsp_qlp_tess_ffi_s{sec:04d}-{fpid}_tess_v01_llc.fits"
        )
        path = cache / f"{sid}_{sec:04d}.fits"
        if sid == 2080945469200565248 and sec == 75:
            url = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=302.867491249&dec=42.7257087348&y=5&x=5&units=px&sector=75"
            cut = cache / "cut75.zip"
            if not cut.exists() and "--offline" not in sys.argv:
                with urllib.request.urlopen(url, timeout=120) as res:
                    cut.write_bytes(res.read())
            with zipfile.ZipFile(cut) as archive:
                blob = archive.read(
                    next(k for k in archive.namelist() if k.endswith(".fits"))
                )
            raw = fits.getdata(io.BytesIO(blob))
            t = raw["TIME"][(raw["QUALITY"] == 0) & np.isfinite(raw["TIME"])]
            dt = abs(dtime(x, t))
            # No overlap with these crossing draws. Do not add this sector to the QLP flux test.
            r = dict(
                source_id=sid,
                tic=tic,
                sector=sec,
                status="TESSCut timing only",
                product=url,
                sha256=hashlib.sha256(blob).hexdigest(),
                n_raw=len(raw),
                n_clean=len(t),
                n_hit=(dt < duration(x)[:, None] / 2).any(1).sum(),
                nearest_days=dt.min(),
            )
            out.append(r)
            continue
        if not path.exists() and "--offline" not in sys.argv:
            for base in [
                "https://archive.stsci.edu/hlsps/",
                "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/",
            ]:
                try:
                    with urllib.request.urlopen(base + rel, timeout=90) as res:
                        data = res.read()
                    assert data.startswith(b"SIMPLE")
                    path.write_bytes(data)
                    break
                except Exception as exc:
                    print(sec, exc)
        r = dict(source_id=sid, tic=tic, sector=sec, product=rel)
        if not path.exists():
            out.append(dict(r, status="QLP unavailable"))
            continue
        h = fits.getheader(path)
        assert int(h["TICID"]) == tic and int(h["SECTOR"]) == sec
        d = fits.getdata(path)
        col = "DET_FLUX" if "DET_FLUX" in d.names else "KSPSAP_FLUX"
        t, y, q = [d[k].astype(float) for k in ("TIME", col, "QUALITY")]
        ok = (q == 0) & np.isfinite(t + y) & (y > 0)
        w = np.median(np.diff(t[ok]))
        flux = (y[ok] / np.median(y[ok]) - 1) * 1e6
        full.append(pd.DataFrame(dict(t=t[ok], y=flux, w=w, sec=sec, dil=1.0, n=1)))
        r.update(
            status="QLP",
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            col=col,
            n_raw=len(t),
            n_clean=ok.sum(),
        )
        if sid == 5664610032864516608:
            old = np.load(root / f"survey/tess/{sid}.npz")
            m = old["sec"] == sec
            ot, oy = old["t"][m], old["y"][m].astype(float)

            def mask(times):
                dt = (
                    times - prior.tc_fit + prior.p_fit / 2
                ) % prior.p_fit - prior.p_fit / 2
                return abs(dt) < prior.duration_fit / 48

            v = mask(t)
            a = mask(ot)
            sy = meantrend(ot, np.median(duration(x)) * 2, oy)
            # Verify matching timestamps by nearest cadence.
            ind = np.argmin(abs(ot[a, None] - t[None, :]), axis=1)
            assert np.max(abs(ot[a] - t[ind])) < 0.1 * w and np.array_equal(
                ind, np.flatnonzero(v)
            )
            r["max_cut_qlp_delta_sec"] = np.max(abs(ot[a] - t[ind])) * 86400
            r.update(
                n_cut_event=a.sum(),
                n_qlp_event=v.sum(),
                n_good_event=(v & ok).sum(),
                q4096=int(((q[v].astype(int) & 4096) > 0).sum()),
                bkg_mid=float(np.nanmedian(d["SAP_BKG"][v])),
                bkg_sector=float(np.nanmedian(d["SAP_BKG"])),
                cut_raw_ppm=np.median(oy[a]),
                cut_filtered_ppm=np.median(sy[a]),
                qlp_event_ppm=np.nanmedian((y[v] - 1) * 1e6),
                qlp_good_event_ppm=(
                    np.median((y[v & ok] - 1) * 1e6) if (v & ok).any() else np.nan
                ),
            )
        out.append(r)
    data = pd.concat(full).sort_values("t")
    np.savez_compressed(
        cache / f"tess/{sid}.npz", **{k: data[k].to_numpy() for k in data}
    )
    signals.base = cache
    s = Series(sid, np.median(duration(x)) * 24, np.median(x[:, 0]))
    _, hit = s.hits(x)
    a = np.random.default_rng(sid).permutation(x[hit])
    dct = dict(
        source_id=sid,
        tic=tic,
        sector="all",
        status="QLP pooled",
        n_clean=s.nc,
        n_cross=len(x),
        n_all=n,
        n_hit=hit.sum(),
        p_hit=hit.sum() / n,
    )
    if len(a):
        k = min(128, (len(a) + 1) // 2)
        res = simulate(
            s, a[:k], a[k : k + 256], np.random.default_rng(sid + 100), N=4999
        )
        dct.update(
            {
                key: res.get(key)
                for key in [
                    "n_temp",
                    "z",
                    "z_neg",
                    "n_events",
                    "fap",
                    "fap_rep",
                    "z_rep",
                    "fit_factor",
                    "n_inj",
                    "rec_phys",
                    "rec_null",
                ]
            }
        )
    if sid == 5664610032864516608:
        dct.update(
            previous_z=prior.z,
            previous_fap=prior.fap,
            previous_z_rep=prior.z_rep,
            previous_fap_rep=prior.fap_rep,
        )
    out.append(dct)
    print(dct, flush=True)
pd.DataFrame(out).to_csv(P / "summary.csv", index=False, float_format="%.10g")
