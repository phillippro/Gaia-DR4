"""Dense integration, group residual checks, and held-out Hipparcos test."""
import argparse
import json
import numpy as np
from scipy.stats import chi2
from gravity import BASE, XY, DATES, covariance, make, arrays
from predictive import compute, orbit, MASS_RATIO
from report import reconstruct
from check import predict

FRAME = ["frame_E", "frame_N", "frame_pmE", "frame_pmN", "frame_plx"]


def q(v):
    return np.round(np.percentile(v, [16, 50, 84], axis=0), 8).tolist()


def dense(case):
    model = make(case)
    diff = []
    for i in range(4):
        with np.load(BASE / case / f"production{i}.npz") as a:
            states = a["p"][[3000, -1], i, :]
        for p in states:
            stats, offset, beta, _, cov = predict(model, p)
            score, out = model(p, True)
            info = out[0]
            L = info[35:156].reshape(11, 11)
            np.testing.assert_allclose(np.linalg.solve(L.T, info[24:35]), beta, atol=1e-5)
            np.testing.assert_allclose(offset, info[10:17], atol=1e-6)
            np.testing.assert_allclose(np.linalg.inv(L @ L.T), cov, atol=1e-7)
            np.testing.assert_allclose(stats, info[6:9], rtol=0, atol=5e-5)
            diff.append(abs(stats - info[6:9]))
    return np.max(diff, axis=0).tolist()


def hip_test(h, r, sd):
    # Fit position, proper motion and parallax to observed minus predicted scans.
    X = h[:, 11:]
    # Adopt several fixed values, no reuse of the target's astrometric solution as a prior.
    result = {}
    normal = np.array([XY[0, 1], -XY[0, 0]]) / np.linalg.norm(XY[0])
    for jitter in [0.0, 1.2, 2.16, 3.0]:
        w = (h[:, 3] ** 2 + jitter ** 2) ** -1
        C = np.linalg.inv(X.T @ (w[:, None] * X))
        delta = r @ (w[:, None] * X) @ C
        u = delta.mean(0)
        V = np.cov(delta.T) + C + np.diag(np.square(sd))
        d2 = float(u[:2] @ np.linalg.solve(V[:2, :2], u[:2]))
        d5 = float(u @ np.linalg.solve(V, u))
        raw = np.median(r, axis=0)
        chi0 = float(raw ** 2 @ w)
        chi1 = float((raw - X @ (C @ X.T @ (w * raw))) ** 2 @ w)
        # Drop one entire satellite orbit at a time.
        cross = []
        for group in np.unique(h[:, 4]):
            v = w * (h[:, 4] != group)
            b = np.linalg.solve(X.T @ (v[:, None] * X), X.T @ (v * raw))
            cross.append(b[:2] @ normal)
        result[str(jitter)] = dict(
            difference_q=q(delta),
            mean=u.tolist(),
            total_sd=np.sqrt(V.diagonal()).tolist(),
            covariance=V.tolist(),
            mahalanobis_pos=np.sqrt(d2),
            mahalanobis_all=np.sqrt(d5),
            cross_track=float(u[:2] @ normal),
            cross_sd=float(np.sqrt(normal @ V[:2, :2] @ normal)),
            omit_orbit_range=[float(min(cross)), float(max(cross))],
            chi_before=chi0,
            chi_after=chi1,
        )
    return result


def evaluate(d, case, frame="global"):
    rows, meta, _ = arrays(frame)
    masks = [rows[:, 1] == i for i in range(4)]
    rv, g, h, img = masks
    sph = img & (rows[:, 4] == 0)
    grav = img & (rows[:, 4] > 0)
    if case == "nohip":
        # Used only for the held-out abscissae. Jitter is varied separately in hip_test.
        d.update({key: np.zeros(len(d["star"])) for key in FRAME + ["J_Hip"]})
    stats = {}
    rr = []
    positions = []
    for i in range(0, len(d["star"]), 192):
        part = {k: v[i : i + 192] for k, v in d.items()}
        check, r = compute(rows, meta, part)
        check["SPHERE"] = ((r[:, sph] / rows[sph, 3]) ** 2).sum(1)
        check["GRAVITY"] = (r[:, grav] ** 2).sum(1)
        if case == "nohip":
            del check["Hipparcos"]
        for k, v in check.items():
            stats.setdefault(k, []).extend(v)
        rr.append(r)
        b = (
            orbit(part, "b", DATES)[0]
            * (part["m_b"] / (part["star"] * MASS_RATIO + part["m_b"]))[:, None]
        )
        xy = (orbit(part, "C", DATES)[0] - b) * part["parallax"][:, None]
        positions.append(np.stack([xy.imag, xy.real], axis=-1))
    r = np.vstack(rr)
    pos = np.vstack(positions)
    diff = XY - pos
    C = covariance()
    chi = np.einsum("bti,tij,btj->b", diff, np.linalg.inv(C), diff)
    np.testing.assert_allclose(chi, stats["GRAVITY"], rtol=1e-9, atol=1e-8)
    # Difference of the two dates removes a common astrometric offset.
    change = diff[:, 1] - diff[:, 0]
    d2 = np.einsum("bi,ij,bj->b", change, np.linalg.inv(C.sum(0)), change)
    count = {
        **meta["n_rv"],
        "Gaia": int(g.sum()),
        "Hipparcos": int(h.sum()),
        "SPHERE": 4,
        "GRAVITY": 4,
    }
    score = {
        k: dict(
            n=count[k], median_chi2=float(np.median(v)), tail=float(np.mean(chi2.sf(v, count[k])))
        )
        for k, v in stats.items()
    }
    result = dict(
        groups=score,
        draws=len(r),
        relative_positions_mas=q(pos),
        residuals_mas=q(diff),
        measured_change=(XY[1] - XY[0]).tolist(),
        predicted_change=q(pos[:, 1] - pos[:, 0]),
        differential_chi2=q(d2),
        differential_tail=float(np.mean(chi2.sf(d2, 2))),
        sphere_residual_sigmas=q(r[:, sph] / rows[sph, 3]),
    )
    if case == "nohip":
        result["heldout_hip"] = hip_test(rows[h], r[:, h], meta["tie"]["sigma"])
    else:
        values = np.median(r[:, h], axis=0) / np.hypot(rows[h, 3], np.median(d["J_Hip"]))
        result["hip_max_abs_standardized"] = float(abs(values).max())
        # Difference after fitting, with frame terms included.
        result["remaining_hip"] = hip_test(rows[h], r[:, h], np.zeros(5))
    return result


def main(case, pilot):
    if pilot:
        p = np.load(sorted((BASE / case / "chain0").glob("0*.npz"))[-1])["p"][-5:].reshape(-1, 24)
        model = make(case)
        d, _ = reconstruct(model, p, model(p), case != "nohip", np.random.default_rng(42))
        res = evaluate(d, case, frame="local")
    else:
        with np.load(BASE / case / "joint_draws.npz") as z:
            d = {k: z[k][::4] for k in z.files}
        res = evaluate(d, case, frame="local" if case == "local" else "global")
        res["max_dense_delta"] = dense(case)
        (BASE / case / "checks.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(case, {k: round(s["median_chi2"], 2) for k, s in res["groups"].items()})
    print("GRAVITY residuals", res["residuals_mas"][1], "delta", res["differential_chi2"])
    item = res["heldout_hip" if case == "nohip" else "remaining_hip"]
    s = item["1.2"]
    print(
        "HIP offset",
        np.round(s["mean"], 3),
        "sd",
        np.round(s["total_sd"], 3),
        "mahalanobis",
        round(s["mahalanobis_pos"], 3),
        "cross",
        s["cross_track"],
        s["omit_orbit_range"],
    )
    print(
        {
            k: round(float(np.median(d[k])), 3)
            for k in ["i_b", "i_C", "m_C", "P_C", "mutual", "J_Hip"]
        },
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("case", nargs="+")
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args()
    for name in args.case:
        main(name, args.pilot)
