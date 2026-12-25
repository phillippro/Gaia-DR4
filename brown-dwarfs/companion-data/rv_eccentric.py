"""At fixed eccentricity, allow any mean anomaly and periastron orientation.

Envelope bounds account for gaps between phase samples. For a fixed phase
the two linear coefficients multiply cos(f)+e and sin(f). Their norm is the
line-of-sight semiamplitude. The geometry is described in METHODS.md.
"""
import numpy as np

from orbits import TAU, ecc_anomaly
from rv_bounds import (
    CASES,
    GJ,
    LU_A,
    LU_B,
    THRESHOLD,
    edge_mass,
    farthest,
    preparation,
    save,
    table,
    windows,
)


def response(g, p, e, t, instant):
    exposures = [np.array([[float(r["epoch"]), 0.0]]) if instant else r["exposures"] for r in g]
    bins = np.r_[0, np.cumsum([len(a) for a in exposures])]
    jd, ex = np.concatenate(exposures).T
    phase = t[:, None] + ((jd - float(g[0]["epoch"])) / p)[None, :]
    root = np.sqrt(1.0 - e ** 2)
    if instant:
        E = ecc_anomaly(phase, e)
        D = 1.0 - e * np.cos(E)
        x = root ** 2 * np.cos(E) / D
        y = root * np.sin(E) / D
    else:
        # Integrate exactly in eccentric anomaly over each exposure.
        duration = ex / (p * 86400.0)
        m = ecc_anomaly(phase - duration * 0.5, e)
        n = ecc_anomaly(phase + duration * 0.5, e)
        x = root ** 2 * (np.sin(n) - np.sin(m)) / (TAU * duration)
        y = root * (np.cos(m) - np.cos(n)) / (TAU * duration)
    X = np.stack([x, y], axis=2)
    return np.add.reduceat(X, bins[:-1], axis=1) / np.diff(bins)[None, :, None]


def sides(X, z, epsilon):
    """Enclose the largest allowed K for any design at distance <= epsilon."""
    Q = X.transpose(0, 2, 1) @ X
    h = np.einsum("kji,j->ki", X, z)
    eig, R = np.linalg.eigh(Q)
    if (eig[:, 0] <= 1.0e-13 * eig[:, 1]).any():
        raise ValueError("Rank loss in bound")
    center = np.einsum("kji,kj->ki", R, h) / eig
    fit = np.linalg.norm(center, axis=1)
    res = np.sqrt(np.maximum(0, z @ z - np.sum(eig * center ** 2, axis=1)))
    inner = farthest(np.sqrt(THRESHOLD / eig), center)
    # The true design has smallest singular value >= s-epsilon. This
    # bounds ||beta||, after which both residual norms can be bounded.
    s = np.sqrt(eig[:, 0])
    outer = np.full(len(s), np.inf)
    ok = s > epsilon
    if ok.any():
        coarse = (np.sqrt(THRESHOLD) + np.linalg.norm(z)) / (s[ok] - epsilon)
        d = np.sqrt(THRESHOLD + (res[ok] + epsilon * fit[ok]) ** 2) + epsilon * coarse
        enlarged = d ** 2 - res[ok] ** 2
        outer[ok] = farthest(np.sqrt(enlarged[:, None] / eig[ok]), center[ok])
        outer[ok] = np.minimum(coarse, outer[ok])
    assert np.all(outer >= inner - 1.0e-7)
    return inner, outer


def bound(prepared, p, e, rtol=0.002, grid=128):
    meta, g, sig, H, z, instant = prepared
    # The norm of the true anomaly derivative w.r.t. cycles is bounded by
    # the angular speed at periastron. Projection is non-expansive.
    rate = TAU * (1 + e) ** 2 / (1 - e ** 2) ** 1.5
    L = rate * np.linalg.norm(1.0 / sig)
    best = 0.0
    stored = 0.0
    total = 0
    phase = (np.arange(grid) + 0.5) / grid
    for level in range(28):
        delta = 0.5 / (grid * 2 ** level)
        batches = []
        for part in np.array_split(phase, int(np.ceil(len(phase) / 256))):
            X = H @ response(g, p, e, part, instant)
            batches.append(sides(X, z, L * delta))
        lower = np.concatenate([a[0] for a in batches])
        upper = np.concatenate([a[1] for a in batches])
        total += len(phase)
        i = int(np.argmax(lower))
        if lower[i] > best:
            best, where = lower[i], phase[i]
        active = upper > best * (1.0 + rtol)
        if (~active).any():
            stored = max(stored, upper[~active].max())
        if not active.any():
            assert best <= stored + 1.0e-7 and stored <= best * (1.0 + rtol) + 1.0e-7
            return dict(
                K_lower_kms=best,
                K_upper_kms=stored,
                phase_near_max=where,
                initial_grid=grid,
                evaluations=total,
                levels=level + 1,
                rel_width=stored / best - 1.0,
            )
        phase = (phase[active, None] + delta * np.array([-0.5, 0.5])).ravel()
    raise ValueError("Needs tighter phase sampling")


def main():
    series = windows()
    out = []
    for sid, rows in series.items():
        periods = [
            float(r["period_d"])
            for r in table("rv_phase_limits")
            if r["source_id"] == sid
            and r["variant"] == "nominal"
            and (
                r["period_d"] in ("10.0", "30.0")
                or float(r["period_d"]) % 1
                and float(r["period_d"]) > 10
            )
        ]
        for variant in ["nominal", "extra noise"] + (
            ["candidate archive times"] if sid == GJ else []
        ):
            prep = preparation(rows, variant)
            for p in periods:
                for e in (0.3, 0.6):
                    if e == 0.3 and variant != "nominal":
                        continue
                    result = bound(prep, p, e)
                    actual = result["K_upper_kms"]
                    print(
                        CASES[sid][0],
                        variant,
                        round(p, 3),
                        e,
                        round(actual, 4),
                        result["evaluations"],
                        flush=True,
                    )
                    for host in [LU_A, LU_B] if sid == LU_A else [sid]:
                        mass = float(
                            edge_mass(
                                host, np.array([p]), np.array([actual * np.sqrt(1.0 - e ** 2)])
                            )[0]
                        )
                        out.append(
                            dict(
                                source_id=host,
                                target=CASES[host][0],
                                **prep[0],
                                period_d=p,
                                ecc=e,
                                **result,
                                edge_mj=mass if np.isfinite(mass) else ""
                            )
                        )
    save("results/rv_ecc_limits.csv", out)


if __name__ == "__main__":
    main()
