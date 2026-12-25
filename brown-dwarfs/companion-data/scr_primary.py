"""An independent 2012 control on A from four like-for-like CRIRES visits.

The slit has a detectable secondary on two other nights in different bands.
Never assign velocities of the dominant trace to B.
"""
from itertools import combinations

import numpy as np
from scipy.ndimage import gaussian_filter1d

from atmosphere import C
from inventory import read, save
from lcr_rv import peak
from orbits import projected
from scr_input import A
from scr_visual import proposed


def uniform(row, z, grid, cut, blur):
    w, y, e, valid, t, d = z
    x = C * np.log(w) + float(row["bary"])
    flux = y / np.maximum(t, 0.25)
    ok = valid * (t > cut)
    wt = ok / (np.hypot(e, 0.025) ** 2)
    f = np.interp(grid, x, flux * wt, left=0.0, right=0.0)
    v = np.interp(grid, x, wt, left=0.0, right=0.0)

    def smooth(win):
        return gaussian_filter1d(f, win) / np.maximum(1.0e-5, gaussian_filter1d(v, win))

    return smooth(blur) - smooth(62.0), v


def edges():
    rows = read("results/scr_locks.csv")
    spec = np.load("scratch/scr_locks.npz")["spec"]
    out = []
    for chip in ["2", "3"]:
        work = {
            a["date"]: (a, q)
            for a, q in zip(rows, spec)
            if a["band"] == "K"
            and a["component"] == "A"
            and a["lock"] == "True"
            and a["chip"] == chip
            and a["nod"] == "all"
        }
        assert len(work) == 5
        grid = np.arange(
            C * np.log(min(x[1][0, 0] for x in work.values())) - 80.0,
            C * np.log(max(x[1][0, -1] for x in work.values())) + 80.0,
            1.0,
        )
        for cut, blur in [(0.75, 2.5), (0.60, 2.5), (0.90, 2.5), (0.75, 1.0), (0.75, 4.0)]:
            z = {k: uniform(r, q, grid, cut, blur) for k, (r, q) in work.items()}
            for a, b in combinations(sorted(z), 2):
                c = peak(z[a], z[b], reach=8)
                out.append(
                    dict(
                        a=a,
                        b=b,
                        chip=chip,
                        cut=cut,
                        blur=blur,
                        same_setup="2012-08-25" not in (a, b),
                        **(c or {})
                    )
                )
    save("results/scr_primary_edges.csv", out)
    return out


def solve(edges, day, chip, cut, blur):
    x = []
    v = []
    cc = []
    for r in edges:
        if chip != "both" and r["chip"] != chip:
            continue
        if (
            not r["same_setup"]
            or r["cut"] != cut
            or r["blur"] != blur
            or "v" not in r
            or r["r"] < 0.6
        ):
            continue
        x.append((day == r["b"]) * 1.0 - (day == r["a"]) * 1.0)
        v.append(r["v"])
        cc.append(r["r"])
    if not x or np.linalg.matrix_rank(x) < len(day) - 1:
        return None
    y = np.linalg.lstsq(x, v, rcond=None)[0]
    res = v - x @ y
    return dict(links=len(v), min_corr=min(cc), edge_rms=np.mean(res ** 2) ** 0.5), y


def fit(edges):
    raw = read("input/scr_spectra.csv")
    nights = sorted({a["date"] for a in raw if a["band"] == "Ks"})
    day = np.array(nights)
    assert len(day) == 4
    variants = []
    info = []
    for cut, blur in [(0.75, 2.5), (0.60, 2.5), (0.90, 2.5), (0.75, 1.0), (0.75, 4.0)]:
        for chip in ("both", "2", "3"):
            sol = solve(edges, day, chip, cut, blur)
            if sol is None:
                continue
            stat, y = sol
            for a, f in zip(day, y):
                info.append(dict(date=a, chip=chip, cut=cut, blur=blur, relative=f, **stat))
            if (chip, cut, blur) == ("both", 0.75, 2.5):
                base = y
            variants.append(y)
    if not variants:
        raise RuntimeError("No common grid")
    details = []
    sep = read("results/scr_slits.csv")
    for j, d in enumerate(day):
        data = [a for a in raw if a["date"] == d]
        z = [a for a in sep if a["date"] == d and a["variant"] == "joint"]
        avg = lambda name: np.mean([float(r[name]) for r in data])
        delta = np.array(variants)[:, j] - base[j]
        details.append(
            dict(
                date=d,
                source_id=A,
                host="SCR J1845-6357 A",
                setting=data[0]["setting"],
                n=len(data),
                bjd_tdb=avg("bjd"),
                dt=avg("dt"),
                relative_kms=base[j],
                span_variants=np.ptp(delta),
                max_variant=max(abs(delta)),
                work_kms=max(0.30, max(abs(delta))),
                wide_rv=np.mean([float(a["relative_rv_one_node"]) for a in z]),
                files="|".join(a["dp_id"] for a in data),
            )
        )
    save("results/scr_primary.csv", details)
    save("results/scr_primary_variants.csv", info)
    return details


def assess(rows):
    q = float(next(r for r in read("results/scr_binary.csv") if r["variant"] == "joint")["q"])
    g = lambda k: np.array([float(a[k]) for a in rows])
    out = []
    for key, shape in proposed().items():
        p, e, phase, c = shape
        rv, K = projected(c, g("dt"), p, e, phase, 249.6548904)
        for floor in (0.30, 0.60, 1.0):
            err = np.maximum(floor, g("work_kms"))
            for wide in (-1, 1):
                y = g("relative_kms") + wide * q / (1.0 + q) * g("wide_rv")
                chi = lambda t: np.sum(((t - np.average(t, weights=1.0 / err ** 2)) / err) ** 2)
                out.append(
                    dict(
                        prediction=key,
                        day=p,
                        K=K,
                        range_kms=np.ptp(rv),
                        wide_node=wide,
                        floor=floor,
                        chi0=chi(y),
                        delta_minus=chi(y + rv) - chi(y),
                        delta_plus=chi(y - rv) - chi(y),
                        best_delta=min(chi(y + rv), chi(y - rv)) - chi(y),
                    )
                )
    save("results/scr_primary_tests.csv", out)


if __name__ == "__main__":
    rows = fit(edges())
    assess(rows)
    print([(r["date"], round(r["relative_kms"], 3), round(r["max_variant"], 3)) for r in rows])
