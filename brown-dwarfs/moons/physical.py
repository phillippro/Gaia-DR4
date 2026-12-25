"""Companion-scale tests and full blind injection/recovery on measured cadences."""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from numba import njit

from search import dark_mass, orientations, reflex, score, tail, wave
from survey import NOISE, SEED, draw, model

# The mass cap is a search convention, not a definition of an exomoon.
PERIODS = np.array([3.0, 10.0, 30.0, 60.0, 82.26734, 100.0, 171.11, 250.0, 300.0])
MASSES = np.array(
    [0.003146, 0.03, 0.1, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 8.93, 10.0, 13.0]
)
N_INJECT = 512


def semiaxis(c):
    """Exact spectral norm of each 2x2 coefficient matrix, on the last axis."""
    a, b, x, y = np.moveaxis(c, -1, 0)
    return 0.5 * (np.hypot(a + y, b - x) + np.hypot(a - y, b + x))


def clipped(gain, alpha, limit):
    scale = np.minimum(1.0, limit / np.maximum(alpha, 1.0e-30))
    return gain * scale * (2.0 - scale)


def coefficients(scan):
    """Map weighted projection coordinates back to four sky coefficients."""
    inv = []
    t = scan.t
    for i in range(0, len(scan.freq), 256):
        sl = slice(i, i + 256)
        phase = 2 * np.pi * scan.freq[sl, None] * t
        x, y = np.cos(phase), np.sin(phase)
        u, v = scan.data[["u", "v"]].to_numpy().T / scan.sigma
        m = np.stack([x * u, y * u, x * v, y * v], axis=2)
        inv.append(np.linalg.inv(scan.bank[sl] @ m))
    return np.concatenate(inv).astype(np.float32)


@njit(cache=True)
def projected_size(a, b, c, d):
    return 0.5 * (np.sqrt((a + d) ** 2 + (b - c) ** 2) + np.sqrt((a - d) ** 2 + (b + c) ** 2))


@njit(cache=True)
def capmax(projected, inv, limit):
    nf, _, n = projected.shape
    peak = np.zeros(n)
    best = np.zeros(n, np.int64)
    for i in range(nf):
        r = inv[i]
        for j in range(n):
            a, b = projected[i, 0, j], projected[i, 1, j]
            c, d = projected[i, 2, j], projected[i, 3, j]
            raw = a * a + b * b + c * c + d * d
            if raw <= peak[j]:
                continue
            size = projected_size(
                r[0, 0] * a + r[0, 1] * b + r[0, 2] * c + r[0, 3] * d,
                r[1, 0] * a + r[1, 1] * b + r[1, 2] * c + r[1, 3] * d,
                r[2, 0] * a + r[2, 1] * b + r[2, 2] * c + r[2, 3] * d,
                r[3, 0] * a + r[3, 1] * b + r[3, 2] * c + r[3, 3] * d,
            )
            if size > limit[i]:
                ratio = limit[i] / size
                raw *= ratio * (2.0 - ratio)
            if raw > peak[j]:
                best[j], peak[j] = i, raw
    return peak, best


def capped_null(s, inv, limit, raw, chunk=96):
    z = s.resid(raw)
    bank = s.bank.reshape(-1, len(s.t))
    best = []
    for i in range(0, z.shape[1], chunk):
        a = bank @ np.ascontiguousarray(z[:, i : i + chunk], dtype=np.float32)
        best.append(capmax(a.reshape(len(s.freq), 4, -1), inv, limit)[0])
    return score(np.concatenate(best) / np.sum(z * z, axis=0), s.df0)


def benchmarks(meta):
    return meta[meta.tier == "benchmark"].sort_values("source_id")


def cap_trials(s, sid, group, limit, inv, n, cache):
    sig = hashlib.sha256()
    sig.update(np.asarray([n, SEED, group[0], group[2]], np.int64).tobytes())
    for a in [group[1], s.t, s.freq, s.sigma, s.x, s.data.y.to_numpy(), limit]:
        sig.update(np.ascontiguousarray(a).tobytes())
    for file in ("epochs.py", "physical.py", "search.py", "survey.py"):
        sig.update(Path(__file__).with_name(file).read_bytes())
    f = cache / (sid + "-" + sig.hexdigest()[:16] + ".npz") if cache is not None else None
    if f and f.exists():
        with np.load(f, allow_pickle=False) as a:
            return {kind: a[kind] for kind in NOISE}
    trial = {}
    for k in NOISE:
        data = draw(s, sid, group, k, n, stage=0)
        trial[k] = capped_null(s, inv, limit, data)
        if not np.isfinite(trial[k]).all():
            raise ValueError("Invalid amplitude-constrained simulation")
    if f:
        f.parent.mkdir(exist_ok=True, parents=True)
        np.savez(f, **trial)
    return trial


def constrained(meta, samples, shared, n, out, cache=None, broad=True):
    peaks, trials = [], {}
    group = meta[meta.source_id.isin(samples) & meta.mass_for_sim_mj.notna()].copy()
    bench = set(benchmarks(group).source_id)
    if not broad:
        group = benchmarks(group)
    for t in group.sort_values("source_id").itertuples():
        sid = t.source_id
        s = model(samples[sid])
        cap = min(13.0, 0.3 * t.mass_for_sim_mj)
        limit = reflex(s.period, cap, t.mass_for_sim_mj, t.parallax_mas)
        gain = clipped(s.gain, s.alpha, limit)
        j = int(gain.argmax())
        inv = coefficients(s)
        check = capmax((s.bank @ s.z).reshape(-1, 4, 1), inv, limit)
        np.testing.assert_allclose(check[0][0], gain[j], rtol=1e-5)
        trials[sid] = cap_trials(s, sid, shared[sid], limit, inv, n, cache)
        a = min(s.alpha[j], limit[j])
        peaks.append(
            dict(
                source_id=sid,
                name=t.name,
                cap_mj=cap,
                host_mj=t.mass_for_sim_mj,
                grid_day=s.period[j],
                score=score(gain[j] / s.chi, s.df0),
                alpha_mas=a,
                free_alpha_mas=s.alpha[j],
                at_cap=s.alpha[j] >= limit[j],
                scale_mj=dark_mass(s.period[j], a, t.mass_for_sim_mj, t.parallax_mas),
            )
        )
        print("Amplitude search", t.name, s.period[j], peaks[-1]["score"], flush=True)
    result = pd.DataFrame(peaks)
    for k in NOISE:
        alltrials = np.maximum.reduce([v[k] for v in trials.values()])
        result[k + "_fap"] = [tail(trials[r.source_id][k], r.score) for r in result.itertuples()]
        top = np.maximum.reduce([trials[sid][k] for sid in sorted(bench)])
        result[k + "_bench"] = [
            tail(top, r.score) if r.source_id in bench else np.nan for r in result.itertuples()
        ]
        result[k + "_99"] = np.quantile(top, 0.99, method="higher")
        if broad:
            result[k + "_all"] = [tail(alltrials, r.score) for r in result.itertuples()]
            result[k + "_all_99"] = np.quantile(alltrials, 0.99, method="higher")
    if broad:
        result.sort_values("score", ascending=False).to_csv(
            out / "constrained_all.csv", index=False, float_format="%.10g"
        )
    result.loc[result.source_id.isin(bench)].to_csv(
        out / "constrained.csv", index=False, float_format="%.10g"
    )
    return result


@njit(cache=True)
def winners(a, b, c, scales):
    """Exact whole-grid maxima for many amplitudes of the same injection."""
    nf, n = a.shape
    nm = len(scales)
    mx = np.zeros((nm, n))
    which = np.zeros((nm, n), dtype=np.int64)
    for i in range(nf):
        for k in range(nm):
            amp = scales[k]
            for j in range(n):
                gain = a[i, j] + amp * (b[i, j] + amp * c[i, j])
                if gain > mx[k, j]:
                    mx[k, j] = gain
                    which[k, j] = i
    return mx, which


@njit(cache=True)
def cap_inject(x, y, inv, limit, scales):
    """Two exact grid searches from one pair of projections for each mass."""
    nf, _, n = x.shape
    nm = len(scales)
    mx = np.zeros((2, nm, n))
    which = np.zeros((2, nm, n), dtype=np.int64)
    for i in range(nf):
        r = inv[i]
        for k in range(nm):
            amp = scales[k]
            for j in range(n):
                a = x[i, 0, j] + amp * y[i, 0, j]
                b = x[i, 1, j] + amp * y[i, 1, j]
                c = x[i, 2, j] + amp * y[i, 2, j]
                d = x[i, 3, j] + amp * y[i, 3, j]
                gain = a * a + b * b + c * c + d * d
                if gain > mx[0, k, j]:
                    mx[0, k, j], which[0, k, j] = gain, i
                if gain <= mx[1, k, j]:
                    continue
                size = projected_size(
                    r[0, 0] * a + r[0, 1] * b + r[0, 2] * c + r[0, 3] * d,
                    r[1, 0] * a + r[1, 1] * b + r[1, 2] * c + r[1, 3] * d,
                    r[2, 0] * a + r[2, 1] * b + r[2, 2] * c + r[2, 3] * d,
                    r[3, 0] * a + r[3, 1] * b + r[3, 2] * c + r[3, 3] * d,
                )
                if size > limit[i]:
                    ratio = limit[i] / size
                    gain *= ratio * (2.0 - ratio)
                if gain > mx[1, k, j]:
                    mx[1, k, j], which[1, k, j] = gain, i
    return mx, which


def injections(s, period, amps, noise, orient, chunk=64, cap=None):
    z0 = s.resid(noise)
    z1 = s.resid((wave(s.data, period) @ orient) / s.sigma[:, None])
    amp = np.asarray(amps)[:, None]
    denom = (
        np.sum(z0 * z0, axis=0)
        + 2 * amp * np.sum(z0 * z1, axis=0)
        + amp ** 2 * np.sum(z1 * z1, axis=0)
    )
    bank = s.bank.reshape(-1, len(s.t))
    values, indices = [], []
    for i in range(0, noise.shape[1], chunk):
        x, y = [
            (bank @ np.ascontiguousarray(z[:, i : i + chunk], dtype=np.float32)).reshape(
                len(s.freq), 4, -1
            )
            for z in (z0, z1)
        ]
        if cap is not None:
            v, j = cap_inject(x, y, cap[0], cap[1], np.asarray(amps))
        else:
            a = np.einsum("ijk,ijk->ik", x, x)
            b = 2 * np.einsum("ijk,ijk->ik", x, y)
            c = np.einsum("ijk,ijk->ik", y, y)
            v, j = winners(a, b, c, np.asarray(amps))
        values.append(v)
        indices.append(j)
    return score(np.concatenate(values, -1) / denom, s.df0), s.period[np.concatenate(indices, -1)]


def wilson(k, n):
    z = 1.95996398454
    p = k / n
    center = (p + z * z / (2 * n)) / (1 + z * z / n)
    delta = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0.0, center - delta), min(1.0, center + delta)


def recovery(meta, samples, shared, summary, count, out):
    rows = []
    caps = pd.read_csv(out / "constrained.csv", dtype={"source_id": str}).set_index("source_id")
    for t in benchmarks(meta).itertuples():
        sid = t.source_id
        s = model(samples[sid])
        cap_mj = caps.loc[sid, "cap_mj"]
        cap = coefficients(s), reflex(s.period, cap_mj, t.mass_for_sim_mj, t.parallax_mas)
        geom = orientations(np.random.default_rng([SEED, 42, int(sid)]), count)
        for kind in NOISE:
            cal = summary["calibration"][kind]
            noise = draw(s, sid, shared[sid], kind, count, stage=17)
            for p in PERIODS:
                scales = reflex(p, MASSES, t.mass_for_sim_mj, t.parallax_mas)
                (stat, cs), (day, cd) = injections(s, p, scales, noise, geom, cap=cap)
                c_hit = cs > caps.loc[sid, kind + "_99"]
                c_ok = c_hit & (np.abs(1 / cd - 1 / p) < 0.5 / s.span)
                freq_ok = np.abs(1 / day - 1 / p) < 0.5 / s.span
                for j, mass in enumerate(MASSES):
                    hit = stat[j] > cal["benchmark_99"]
                    correct = (hit & freq_ok[j]).sum()
                    lo, hi = wilson(correct, count)
                    ccount = int(c_ok[j].sum())
                    clo, chi = wilson(ccount, count)
                    rows.append(
                        dict(
                            source_id=sid,
                            name=t.name,
                            noise=kind,
                            cap_mj=cap_mj,
                            within_cap=mass <= cap_mj,
                            capped_hits=int(c_hit[j].sum()),
                            capped_correct=ccount,
                            capped_fraction=ccount / count,
                            capped_lo95=clo,
                            capped_hi95=chi,
                            host_mj=t.mass_for_sim_mj,
                            period_d=p,
                            moon_mj=mass,
                            alpha_mas=scales[j],
                            n=count,
                            hits=hit.sum(),
                            correct=correct,
                            fraction=correct / count,
                            lo95=lo,
                            hi95=hi,
                            all_correct=((stat[j] > cal["all_99"]) & freq_ok[j]).sum(),
                        )
                    )
        print("Recovery", t.name, flush=True)
    result = pd.DataFrame(rows)
    result.to_csv(out / "recovery.csv", index=False, float_format="%.10g")
    limits = []
    for key, group in result.groupby(["source_id", "name", "noise", "period_d"], sort=False):
        record = dict(zip(["source_id", "name", "noise", "period_d"], key))
        frac = group.fraction.to_numpy()
        for percent in (50, 90):
            ok = np.minimum.accumulate(frac[::-1])[::-1] >= percent / 100
            record[f"mass{percent}_mj"] = group.loc[ok, "moon_mj"].min() if ok.any() else np.nan
        for mass in (1, 5, 13):
            a = group[group.moon_mj == mass].iloc[0]
            record[f"frac{mass}"] = a.fraction
            record[f"capped_frac{mass}"] = a.capped_fraction if a.within_cap else np.nan
        small = group[group.within_cap]
        for percent in (50, 90):
            frac = small.capped_fraction.to_numpy()
            ok = np.minimum.accumulate(frac[::-1])[::-1] >= percent / 100
            record[f"capped_mass{percent}_mj"] = (
                small.loc[ok, "moon_mj"].min() if ok.any() else np.nan
            )
        limits.append(record)
    pd.DataFrame(limits).to_csv(out / "limits.csv", index=False, float_format="%.8g")
