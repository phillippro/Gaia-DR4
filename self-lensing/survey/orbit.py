"""Conjunctions with the luminous primary receding at the ascending node."""

from pathlib import Path

import numpy as np
import pandas as pd

import oo_draw

base = Path(__file__).resolve().parent
TIC = 1957170078000152064
C5, C6 = 5213080743808714112, 4763604543604790272


def nss(row, n, rng):
    C = np.eye(5)
    C[np.tril_indices(5, -1)] = np.nan_to_num(
        [getattr(row, "corr_" + str(k), 0) for k in range(10)]
    )
    C = C + C.T - np.eye(5)
    eig, v = np.linalg.eigh(C)
    if eig[0] < -1.0e-4:
        raise ValueError(f"{row.source_id} invalid covariance")
    step = (rng.normal(size=(n, 5)) * np.sqrt(eig.clip(0))) @ v.T
    return (
        np.array([row.P, row.e, row.i, row.w, row.tp])
        + np.nan_to_num([row.sP, row.se, row.si, row.sw, row.stp]) * step
    )


def samples(row, n, seed=0):
    """Rows: P, front conjunction BTJD, |b|, radial crossing time d, central amplitude ppm, net uniform disk ppm, RE/R1, node."""
    rng = np.random.default_rng((int(row.source_id) + seed * 370091) % 2**63)
    if row.source_id == TIC and getattr(row, "origin", "NSS") == "NSS":
        m = pd.read_csv(base.parent / "data/tic119830871.csv.gz")
        m = m.iloc[rng.choice(len(m), n, replace=(n > len(m)))] if n != len(m) else m
        return np.array(
            [
                m.P,
                m.tc,
                abs(m.b),
                m.tau,
                m.A0,
                m.A0 * (1 - m.u / 3),
                np.sqrt(m.A0 * (1 - m.u / 3) / 2e6),
                np.zeros(len(m)),
            ]
        ).T
    if row.source_id in (C5, C6) and row.label == "known":
        x = (
            pd.read_csv(base.parent / "data/targets.csv")
            .set_index("source_id")
            .loc[row.source_id]
        )
        b = abs(x.cosi) * x.a_au * 215.032 / x.R1
        amp = 1030 if row.source_id == C5 else 302
        return np.tile(
            [
                x.P,
                x.tc,
                b,
                x.P * x.R1 / (2 * np.pi * x.a_au * 215.032),
                amp / (0.5 + 0.5 * np.sqrt(1 - b * b)),
                amp * 0.83,
                0.02,
                0.0,
            ],
            (n, 1),
        )
    isoo = isinstance(getattr(row, "oo_corr", None), str)
    q = oo_draw.draw(row, n, rng) if isoo else nss(row, n, rng)
    P, e, i, w, tp = q.T
    sel = (e >= 0) & (e < 1) & (P > 0) & (i >= 0) & (i <= 180)
    P, e, i, w, tp = q[sel].T
    node = rng.integers(2, size=len(P)) if not row.rv else np.zeros(len(P))
    w = np.radians(w) + np.pi * node
    inc = np.radians(i)
    # Minimise sky-plane separation near inferior conjunction of lens. Newton corrections
    # are bounded and only needed near edge-on solutions.
    f = np.pi / 2 - w
    for _ in range(3):
        s = np.sin(f + w)
        c = np.cos(f + w)
        k = np.sin(inc) ** 2
        L = e * np.sin(f) / (1 + e * np.cos(f))
        g = L * (1 - k * s * s) - k * s * c
        h = (
            (e * np.cos(f) + e * e) / (1 + e * np.cos(f)) ** 2 * (1 - k * s * s)
            - 2 * k * s * c * L
            + k * (s * s - c * c)
        )
        f -= np.where(
            (abs(np.cos(inc)) < 0.38) & (h > 0.2),
            np.clip(g / np.maximum(h, 0.2), -0.08, 0.08),
            0,
        )
    a = 215.032 * ((row.m1 + row.m2) * (P / 365.25) ** 2) ** (1 / 3)
    sep = a * (1 - e * e) / (1 + e * np.cos(f))
    z = sep * np.sin(f + w) * np.sin(inc)
    b = np.sqrt(np.maximum(0, (sep - z) * (sep + z))) / row.r1
    E = np.arctan2(np.sqrt(1 - e * e) * np.sin(f), e + np.cos(f))
    tc = tp + P * (E - e * np.sin(E)) / (2 * np.pi)
    vel = 2 * np.pi * a / P / np.sqrt(1 - e * e)
    vsky = vel * np.hypot(
        np.sin(w + f) + e * np.sin(w), np.cos(inc) * (np.cos(w + f) + e * np.cos(w))
    )
    tau = row.r1 / vsky
    RE2 = 8.490e-6 * row.m2 * z
    # Nauenberg zero-temperature CO WD for WD and ambiguous massive WD/NS systems
    rw2 = (
        0.0112**2 * max(0, (1.44 / row.m2) ** (2 / 3) - (row.m2 / 1.44) ** (2 / 3))
        if row.m2 < 1.44
        else 0
    )
    net = (2 * RE2 - rw2) / row.r1**2 * 1e6
    valid = (a * (1 - e) > row.r1 + np.sqrt(rw2)) & (z > 0)
    return np.array(
        [P, tc, b, tau, net / (1 - 0.5 / 3), net, np.sqrt(RE2) / row.r1, node]
    ).T[valid]


def duration(x):
    return 2 * x[:, 3] * np.sqrt(np.maximum(0, 1 - x[:, 2] ** 2))


def dtime(x, t):
    dt = np.asarray(t)[None, :] - x[:, 1, None]
    p = x[:, 0, None]
    return dt - p * np.rint(dt / p)
