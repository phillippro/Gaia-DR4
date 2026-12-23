"""Matched-filter search, target-wide empirical calibration and held-out injections."""

import os
import sys
import time
from multiprocessing import Pool
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy import sparse

from orbit import C5, C6, TIC, base, duration, samples
from screen import targets
from signals import Series, matrix, norm

R = base / "results"
TMP = base / "runs"
TMP.mkdir(exist_ok=True)
NNULL = 1999


def quant(a, p=0.5):
    return np.quantile(a, p) if len(a) else np.nan


def score(z, n):
    t, a, b = np.split(z, 3, axis=0)
    q = np.minimum(t, 2 * np.minimum(a, b))
    q[n < 2] = -np.inf
    return t, q


def assess(z, num):
    u, v = score(z, num)
    a = u.argmax(axis=0)
    b = v.argmax(axis=0)
    return np.max(u, axis=0), np.max(v, axis=0), a, b


def simulate(d, bank, trial, rng, N=NNULL):
    S, A, B, num = matrix(d, bank)
    U, V, W = [norm(m)[0] for m in [S, A, B]]
    H = sparse.vstack((U, V, W)).tocsr()
    idx = np.unique(H.indices)
    H = H[:, idx].astype("f4").tocsr()
    zz = H @ d.y[idx]
    (best, rep, ii, jj) = assess(zz, num)
    inv = assess(-zz, num)[0]
    out = {
        "n_temp": len(bank),
        "n_rep_temp": int(sum(num > 1)),
        "z": best,
        "z_neg": inv,
        "n_events": num[ii],
        "z_rep": rep if np.isfinite(rep) else np.nan,
    }
    j = jj if rep >= 6 else ii
    g = U[j, : d.ng]
    u = U[j, d.ng :]

    def part(a, y):
        w = np.sqrt(a.multiply(a).sum())
        return float((a @ y)[0] / w) if w > 0 else np.nan

    an = np.sqrt(S[j].multiply(S[j]).sum())
    out.update(
        z_gaia=part(g, d.y[: d.ng]),
        z_tess=part(u, d.y[d.ng :]),
        fit_factor=zz[j] / an if an > 0 else np.nan,
        p_fit=bank[j, 0],
        tc_fit=bank[j, 1],
        b_fit=bank[j, 2],
        duration_fit=duration(bank[j : j + 1])[0] * 24,
        n_fit=num[j],
        zA=zz[j + len(bank)],
        zB=zz[j + 2 * len(bank)],
    )

    def noise(k):
        return H @ d.shifted(idx, rng, k)

    # Calibrate maximum over the same bank, preserving within-sector order.
    def controls(n):
        size = min(256, max(8, int(1.0e7 / max(len(idx), 1))))
        null = [assess(noise(min(size, n - k)), num)[:2] for k in range(0, n, size)]
        return np.hstack(null)

    q = controls(N)

    def exceedances(col, x):
        # Count equal scores. A repeated rotation of a finite visit series
        # must carry at least the same weight as the observed alignment.
        return np.sum(q[col] >= x - 1e-10 * max(abs(x), 1))

    def fap(col, x):
        return (1 + exceedances(col, x)) / (q.shape[1] + 1)

    if rep >= 6 and fap(1, rep) <= 0.002 and N >= 1999:
        # Resolve the 1% family-wise tail at >= 1,000 targets.
        n = 0
        while n < 199999 - N and exceedances(1, rep) < 5:
            k = min(5000, 199999 - N - n)
            q = np.hstack([q, controls(k)])
            n += k
    out.update(
        n_null=q.shape[1],
        fap=fap(0, best),
        fap_rep=fap(1, rep) if rep != -np.inf else np.nan,
    )
    if not len(trial):
        return out
    V0, _, _, nev = matrix(d, trial)
    normed, amp = norm(V0)
    match = (U @ normed.T).toarray()
    z0 = noise(len(trial))
    zs = H @ d.inject(V0, idx)
    tg = np.maximum(5.0, np.quantile(q[0], 0.99))
    tr = np.maximum(6.0, np.quantile(q[1], 0.99)) if (num >= 2).any() else np.inf
    out.update(
        n_inj=len(trial),
        n_inj_rep=int((nev >= 2).sum()),
        ideal=quant(amp),
        z_cut=tg,
        rep_cut=tr if np.isfinite(tr) else np.nan,
    )
    for mul, lab in [(0, "null"), (0.5, "half"), (1, "phys"), (2, "twice")]:
        z = z0 + mul * zs
        z1, z2, i, j = assess(z, num)
        ix = np.arange(len(i))
        ok = (z1 > tg) & (match[i, ix] >= 0.5)
        rp = (z2 > tr) & (match[j, ix] >= 0.5) & (nev >= 2)
        out["rec_" + lab] = int(ok.sum())
        out["repeat_" + lab] = int(rp.sum())
    return out


def run(row, save=True):
    sid = row.source_id
    tag = f"{sid}_{row.origin}"
    dest = TMP / (tag + ".csv")
    if (
        save
        and dest.exists()
        and dest.stat().st_mtime
        > max(
            [
                p.stat().st_mtime
                for p in [
                    base / f"phot/{sid}.npz",
                    base / f"tess/{sid}.npz",
                    base / "search.py",
                    base / "signals.py",
                    base / "orbit.py",
                    R / "geometry.csv",
                ]
                if p.exists()
            ]
            + [0]
        )
    ):
        return
    rng = np.random.default_rng(sid % 2147483647 + 417)
    c = sid in (C5, C6)
    x = samples(row, int(row.n_draw))
    n = len(x)
    x = x[(x[:, 2] < 1) & (x[:, 4] > 0)]
    h = duration(x) * 24
    data = Series(sid, np.median(h) if len(h) else 4.0, row.P)
    gh, th = data.hits(x)
    hit = gh | th
    m = int(hit.sum())
    res = {
        "source_id": sid,
        "origin": row.origin,
        "label": row.label,
        "kind": row.kind,
        "control": c,
        "alternate": row.alternate,
        "n_valid": n,
        "n_positive": len(x),
        "n_visits": data.ng,
        "n_af": data.nccd,
        "n_transit_raw": data.nvisit_raw,
        "n_af_raw": data.nraw,
        "n_sectors": len(data.tess),
        "n_cadences": data.nc,
        "n_bins": len(data.t) - data.ng,
        "dmin": data.dmin if data.nc else np.nan,
        "dmax": data.dmax if data.nc else np.nan,
        "noise_g": quant(data.s[: data.ng]),
        "noise_t": quant(data.s[data.ng :]),
        "n_g": int(gh.sum()),
        "n_t": int(th.sum()),
        "n_hit": m,
        "p_g": gh.sum() / max(1, n) if data.ng else np.nan,
        "p_t": th.sum() / max(1, n) if data.nc else np.nan,
        "p_any": m / max(1, n) if len(data.t) else np.nan,
        "n_inj": 0,
        "n_temp": 0,
    }
    if data.ng and data.gprob.max() > 0:
        j = data.gprob.argmax()
        res.update(
            g_prob=data.gprob[j] / n,
            g_z=data.y[j],
            g_btjd=data.t[j],
            g_tid="id" + str(data.g[2][j]),
        )
    if m:
        # Use all available data for this source; split orbital samples before injection.
        a = rng.permutation(x[hit])
        l = min(128, max(1, (len(a) + 1) // 2))
        bank = a[:l]
        trial = a[l : l + 256]
        if row.label == "known":
            bank = a[:1]
            trial = a[1:257]
        res.update(simulate(data, bank, trial, rng))
    if save:
        pd.DataFrame([res]).to_csv(dest, index=False, float_format="%.10g")
    return res


def jobs():
    d = targets()
    r = pd.read_csv(R / "geometry.csv")
    assert (d.source_id == r.source_id).all() and (d.origin == r.origin).all()
    d["n_draw"] = r.n_draw
    d = d[r.p_plus > 0].copy()
    # C6 is inside the SB1 extension. C5 is external.
    controls = pd.read_csv(base / "inputs/controls.csv")
    ext = controls[controls.source_id == C5].assign(
        origin="C5", n_draw=32768, alternate=False
    )
    known = controls.assign(label="known", origin="fixed", n_draw=4096, alternate=False)
    d = pd.concat([d, ext, known], ignore_index=True)
    ids = {int(f.stem) for dn in ["phot", "tess"] for f in (base / dn).glob("*.npz")}
    return [SimpleNamespace(**m) for m in d[d.source_id.isin(ids)].to_dict("records")]


if __name__ == "__main__":
    work = jobs()
    if sys.argv[1:]:
        work = [r for r in work if str(r.source_id) in sys.argv[1:]]
    print("searching", len(work), flush=True)
    start = time.time()
    with Pool(int(os.getenv("NWORK", "4"))) as pool:
        for j, v in enumerate(pool.imap_unordered(run, work, chunksize=1)):
            if j % 50 == 0:
                print(j, round(time.time() - start, 2), flush=True)
            if (
                v
                and v["n_temp"]
                and (
                    v["control"]
                    or v.get("z_rep", 0) >= 5
                    or v["source_id"] in (TIC, 6081751760764752640, 4477619404565816448)
                )
            ):
                print(
                    v["source_id"],
                    v["origin"],
                    {
                        k: round(v[k], 5)
                        for k in (
                            "z",
                            "z_neg",
                            "z_rep",
                            "fap",
                            "fap_rep",
                            "n_inj",
                            "rec_phys",
                        )
                        if k in v
                    },
                    flush=True,
                )
    if not sys.argv[1:]:
        result = pd.concat(
            [pd.read_csv(TMP / f"{r.source_id}_{r.origin}.csv") for r in work],
            ignore_index=True,
        )
        result.to_csv(R / "search.csv", index=False, float_format="%.10g")
