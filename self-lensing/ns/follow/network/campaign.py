"""2027 single-target campaigns. Work in a temporary directory. See README."""

from pathlib import Path
from ctypes import CDLL, c_int, c_uint64
from numpy.ctypeslib import ndpointer
import argparse
import numpy as np
import pandas as pd
from scipy.special import ndtri
from multiprocessing import Pool

D = Path(__file__).resolve().parent
INSTR = [
    "Tianyu",
    "Milankovic",
    "TRAPPIST-N",
    "SPECULOOS-N",
    "TRAPPIST-S",
    "SPECULOOS-S",
    "NGTS8",
]
# white, correlated, weather probability shift, jump, degree
TESTS = {
    "base": (1, 1, 0, 350, 1),
    "clear": (1, 1, 1, 350, 1),
    "excellent": (0.65, 0.40, 0.10, 150, 1),
    "poor": (1.45, 1.8, -0.15, 700, 1),
    "quadratic": (1, 1, 0, 350, 2),
    "jump": (1, 1, 0, 1200, 1),
    "noRV": (1, 1, 0, 350, 1),
    "floor": (0.5, 0.2, 1, 0, 1),
    "nojump": (1, 1, 0, 0, 1),
    "redhalf": (1, 0.5, 0, 350, 1),
    "extraRS": (1, 1, 0, 350, 1),
}


def call(i, cycle, cfg, bank):
    mod = CDLL(str(Path("kernel.so").resolve()))
    fn = mod.simulate
    fn.restype = None
    arr = ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    fn.argtypes = [c_int] * 4 + [
        c_uint64,
        arr,
        arr,
        ndpointer(dtype=np.float32, flags="C_CONTIGUOUS"),
    ]
    assert bank.shape[1] == 2 and len(bank) <= 60 and cfg.shape[1] == 14
    assert np.isfinite(cfg).all() and (cfg[:, 13] <= 2).all()
    y = np.zeros((len(cfg), 6, len(bank)), np.float32)
    fn(
        len(cfg),
        len(bank),
        i,
        cycle,
        20562017,
        np.ascontiguousarray(cfg, float),
        np.ascontiguousarray(bank, float),
        y,
    )
    assert np.isfinite(y).all()
    return y


def bank_for(tag, mode):
    durations = [36, 78, 132] if tag == "N" else [168, 204, 240]
    phases = np.arange(-36, 37, 18)
    if mode == "noRV" and tag == "N":
        phases = np.arange(-270, 271, 30)
    return np.array([(v, h) for v in phases for h in durations], float)


def pieces(args):
    tag, mode, cy, nd = args
    x = np.load("network_draws_" + tag + ".npz")
    bank = bank_for(tag, mode)
    nw, red, dp, jump, degree = TESTS[mode]
    key = "0" if mode == "noRV" else "fit"
    pred = (x["tc" + key] + cy * x["P" + key])[:nd]
    early = tag == "S" and cy < 47
    assert not early or mode == "noRV"
    if key == "0":
        pred = np.full(
            nd,
            pd.read_csv(D / ("early_centers.csv" if early else "centers.csv"))
            .query("target==@tag and cycle==@cy")
            .center_btjd.item(),
        )
    truth = (x["tc"] + cy * x["P"])[:nd]
    dt = (truth - pred) * 1440
    pmap = "N" if tag == "N" else "S"
    rows = pd.read_csv(D / ("early.csv" if early else "windows.csv")).query(
        "target==@pmap and cycle==@cy"
    )
    span = 300 if tag == "N" else 420
    if mode == "noRV" and tag == "N":
        span = 660
    manifest = []
    for i, r in rows.groupby("index"):
        i = int(i)
        # One handoff block per instrument per epoch. Select by predicted center only.
        avail = r.loc[~r.moon_block | (mode == "extraRS")].copy()
        if not len(avail):
            continue
        lo = (avail.lo.to_numpy()[:, None] - pred) * 1440
        hi = (avail.hi.to_numpy()[:, None] - pred) * 1440
        edge = float(np.max(bank[:, 1]) / 2 + np.max(abs(bank[:, 0])))
        ov = np.minimum(hi, edge) - np.maximum(lo, -edge)
        k = np.argmax(ov, axis=0)
        keep = ov[k, np.arange(nd)] >= 9
        if not np.any(keep):
            continue
        chosen = avail.iloc[k]
        # Set integer 3-min integration centers relative to RV conjunction.
        low = np.ceil((lo[k, np.arange(nd)] + 1.5) / 3) * 3
        high = np.floor((hi[k, np.arange(nd)] - 1.5) / 3) * 3
        length = np.minimum(span // 3, 1 + (high - low) / 3).astype(int)
        first = np.maximum(low, np.minimum(-span / 2, high - 3 * (length - 1)))
        take = keep & (length >= 18)
        ii = 5 if i == 6 else i
        rng = np.random.default_rng(140007 + cy * 977 + ii)
        common = np.random.default_rng(245780 + cy * 1301).normal(size=nd)
        rho = 0.45 if i >= 4 else (0.25 if i in [2, 3] else 0.0)
        z = np.sqrt(rho) * common + np.sqrt(1 - rho) * rng.normal(size=nd)
        prob = np.clip(chosen.weather_p.values + dp, 0.03, 1)
        usable = take & (z <= ndtri(prob))
        gap = (rng.random(nd) < 0.25) & (dp < 1)
        gap_size = rng.integers(4, 16, size=nd) * gap
        gap_start = np.floor(length * (0.2 + 0.45 * rng.random(nd)))
        # Nightly zero and slope are projected out. Residual step after a gap, or a reset.
        shift = jump * (gap | (rng.random(nd) < 0.1))
        white = chosen.white.values * nw * chosen.sky_factor.values
        re = chosen.red.values * red
        cfg = np.column_stack(
            [
                first,
                length * usable,
                dt,
                x["duration"][:nd],
                x["b"][:nd],
                x["u"][:nd],
                x["peak"][:nd],
                gap_start,
                gap_size,
                white,
                re,
                chosen.dilution,
                shift,
                np.full(nd, degree),
            ]
        )
        # Ex ante score: expected inverse amplitude variance, no realized weather or truth.
        if mode in ["base", "noRV"]:
            c0 = cfg.copy()
            c0[:, 1] = length * take
            c0[:, 8] = 0
            c0[:, 12] = 0
            # Fewer exact template evaluations by grouping identical uninterrupted designs.
            unique, idx, back = np.unique(
                c0[:, [0, 1, 9, 10, 11]], axis=0, return_index=True, return_inverse=True
            )
            info = call(i, cy, c0[idx], bank)[:, 0, :].mean(1)[back.ravel()]
            plan = info * chosen.weather_p.values
            # Discount simultaneous instruments at Paranal. Their atmosphere is shared.
            if i >= 5:
                plan *= 0.82
        else:
            plan = np.zeros(nd)
        y = call(i, cy, cfg, bank)
        # Omit inactive streams. 'extraRS' may admit a previously omitted bright night.
        if mode == "extraRS" and i == 1:
            c0 = cfg.copy()
            c0[:, 1] = length * take
            c0[:, 8] = 0
            c0[:, 12] = 0
            _, idx, back = np.unique(
                c0[:, [0, 1, 9, 10, 11]], axis=0, return_index=True, return_inverse=True
            )
            plan = (
                call(i, cy, c0[idx], bank)[:, 0, :].mean(1)[back.ravel()]
                * chosen.weather_p.values
            )
        prefix = Path("cache") / f"{tag}_{mode}_{cy}_{i}"
        # Store raw scores only locally. Two noise draws calibrate, two validate.
        stats = np.column_stack(
            [
                plan,
                take,
                usable,
                (length - gap_size) * 3 * usable,
                length * 3 * take,
                dt,
                first,
                first + length * 3,
                chosen.index.values,
            ]
        )
        np.save(str(prefix) + "_stat", stats)
        np.save(prefix, y)
        manifest.append((cy, i))
    return manifest


def prepare(target, mode, n, jobs):
    Path("cache").mkdir(exist_ok=True)
    win = pd.read_csv(D / "windows.csv").query("target==@target")
    cycles = sorted(win.cycle.unique())
    with Pool(jobs) as pool:
        res = pool.map(pieces, [(target, mode, int(c), n) for c in cycles])
    ids = np.array([pair for group in res for pair in group], int)
    np.save(f"cache/{target}_{mode}_ids", ids)
    print(target, mode, len(ids), "instruments x cycles", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--targets", default="NS")
    p.add_argument("--modes", nargs="+", default=list(TESTS))
    p.add_argument("--n", type=int, default=12000)
    p.add_argument("--jobs", type=int, default=5)
    args = p.parse_args()
    for mode in args.modes:
        for tag in args.targets:
            prepare(tag, mode, args.n, args.jobs)
