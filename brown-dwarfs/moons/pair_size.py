"""Conditional amplitude checks for already selected matched-pair waveforms.

All diagnostics condition on a fixed period, eccentricity, phase and error model.
They do not account for selecting the waveforms and are not detection tests.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f

import joint_shapes
import predict_size
import relative
from catalog import table
from download import ROOT
from epochs import blocks
from orbit_limit import solve
from search import angular, dark_mass, reflex, wave
from survey import N_NULL, SEED


def physical_scale(period, parallax, axis):
    """Most favourable dark companion under m <= 13 and m/M <= 0.30."""
    if not (period > 0 and parallax > 0 and axis > 0):
        raise ValueError("Positive period, parallax and semimajor axis required")
    h = 13 / 0.30
    cap = reflex(period, 13.0, h, parallax)
    # At m = 13 solve for M. As m decreases, M/m also decreases.
    high = (h + 13) * (cap / axis) ** 1.5 - 13
    return dict(
        envelope_mas=cap,
        required_parallax_mas=parallax * axis / cap,
        host_max_at_13_mj=high if high > 0 else np.nan,
        ratio_min_at_13=13 / high if high > 0 else np.nan,
    )


class Profile:
    """Conditional loss as a function of the operator-norm ceiling, in mas."""

    def __init__(self, r, z):
        self.r = r
        self.z = z
        top, *_, low = np.linalg.svd(r, compute_uv=False)
        if low < 1.0e-8 * top:
            raise ValueError("Nearly singular projected waveform")
        self.step = 1 / top ** 2
        self.momentum = (top - low) / (top + low)
        self.best = np.linalg.solve(r, z)
        self.axis = angular(self.best)[0]

    def fit(self, limit):
        if limit < 0:
            raise ValueError("Negative semimajor axis")
        if limit == 0:
            return self.z @ self.z, np.zeros(4)
        if limit >= self.axis:
            return 0.0, self.best.copy()
        answer = solve(
            self.r,
            *self.z,
            limit,
            self.step,
            self.momentum,
            -np.inf,
            1.0e-11 * (1 + self.z @ self.z)
        )
        c = np.array(answer[1:5])
        miss = self.z - self.r @ c
        return miss @ miss, c

    def lower(self, loss):
        """Smallest possible amplitude in the four-coefficient loss ellipsoid."""
        if loss < 0:
            raise ValueError("Negative ellipsoid radius")
        if loss >= self.z @ self.z:
            return 0.0, np.zeros(4)
        if loss == 0:
            return self.axis, self.best.copy()
        lo, hi = 0.0, self.axis
        result = self.best.copy()
        for _ in range(46):
            mid = (lo + hi) * 0.5
            cost, c = self.fit(mid)
            if cost > loss:
                lo = mid
            else:
                hi, result = mid, c
        return hi, result


def grouped_f(q0, q, residual, labels, sid, n):
    """Studentised coefficient errors with one random sign per visit group."""
    rng = np.random.default_rng([SEED, 930, int(sid)])
    k = int(labels.max()) + 1
    hat = np.column_stack([q0, q])
    df = len(labels) - hat.shape[1]
    a = 1 - np.sum(hat ** 2, axis=1)
    if np.min(a) <= 1.0e-9 or df <= 0:
        raise ValueError("Insufficient residual degrees of freedom")
    # Project the entire group contribution once. Squared lengths of the draw
    # before projection do not depend on the signs.
    g = np.zeros((len(labels), k))
    g[np.arange(len(labels)), labels] = residual / np.sqrt(a)
    signs = 2.0 * rng.integers(2, size=(n, k), dtype=np.int8) - 1.0
    w = signs @ (hat.T @ g).T
    denom = np.sum(g ** 2) - np.sum(w ** 2, axis=1)
    if np.min(denom) <= 0:
        raise ValueError("Degenerate sign draw")
    return (df / 4) * np.sum(w[:, -4:] ** 2, axis=1) / denom


def deletions(s, matrix, group):
    """Retain the published visit corrections and refit all linear terms."""
    x = np.column_stack([s.w, matrix])
    y = s.data.y.to_numpy() / s.sigma
    axes = []
    for label in np.unique(group):
        keep = group != label
        beta, _, rank, _ = np.linalg.lstsq(x[keep], y[keep], rcond=None)
        if rank == x.shape[1] and int(keep.sum()) > rank:
            axes.append(angular(beta[-4:])[0])
    if not axes:
        raise ValueError("No full-rank group deletion")
    return np.array(axes)


def measure(s, peak, n):
    """Fit one matched series at the published period, eccentricity and phase."""
    sid, p, e, phase = peak.source_id, peak.grid_day, peak.ecc, peak.phase
    matrix = wave(s.data, p, e, -phase * p) / s.sigma[:, None]
    q, r = np.linalg.qr(s.resid(matrix))
    z = q.T @ s.z
    profile = Profile(r, z)
    resid = s.z - q @ z
    df = s.df0 - 4
    scale_sq = (resid @ resid) / df
    a = physical_scale(p, peak.parallax_mas, profile.axis)
    cap = a["envelope_mas"]
    loss, coeff = profile.fit(cap)
    group = blocks(s.t)
    draws = grouped_f(s.q, q, resid, group, sid, n)
    wild = np.sort(draws)[min(n, int(np.ceil(0.95 * (n + 1)))) - 1]
    deleted = deletions(s, matrix, group)
    row = dict(
        source_id=sid,
        companion_id=peak.companion_id,
        name=peak.name,
        formal_pair=peak.formal_pair,
        matched=len(group),
        groups=group[-1] + 1,
        grid_day=p,
        ecc=e,
        phase=phase,
        parallax_mas=peak.parallax_mas,
        host_mj=peak.host_mj,
        nominal_limit_mas=peak.limit_mas,
        free_mas=profile.axis,
        free_dark_mj=dark_mass(p, profile.axis, peak.host_mj, peak.parallax_mas),
        **a,
        free_chi2=resid @ resid,
        df=df,
        envelope_loss=loss,
        envelope_f=loss / (4 * scale_sq),
        n_sign=n,
        deletion_n=len(deleted),
        deletion_min_mas=deleted.min(),
        deletion_max_mas=deleted.max(),
        deletion_above=int((deleted > cap).sum())
    )
    for law, cut in [("gaussian", f.ppf(0.95, 4, df)), ("wild", wild)]:
        lower, vec = profile.lower(4 * scale_sq * cut)
        row[law + "_f95"] = cut
        row[law + "_lower_mas"] = lower
        row[law + "_over"] = bool(lower > cap)
        row.update({law + "_" + k: v for k, v in zip("AFBG", vec)})
    row.update({"envelope_" + k: v for k, v in zip("AFBG", coeff)})
    return row


def process(root, out, n=N_NULL):
    pairs = table(out, "relative_shapes")
    peaks = {r.source_id: r for r in pairs[pairs.winner].itertuples()}
    rows = []
    followup = {}
    for job in relative.distinct(joint_shapes.jobs_for(root, out, n)):
        info, data = relative.prepare(job)
        if data is None:
            continue
        sid = info["source_id"]
        if sid in predict_size.SELECTED:
            followup[sid] = job
        row = measure(data[0], peaks[sid], n)
        rows.append(row)
    df = pd.DataFrame(rows).sort_values("source_id")
    if set(df.source_id) != set(peaks) or len(df) != len(peaks):
        raise ValueError("Missing matched series")
    df.to_csv(out / "pair_size.csv", index=False, float_format="%.13g")
    print("Fixed-waveform size checks", len(df), "pairs")
    predict_size.process(followup, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / "observed")
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    process(args.cache, args.out)
