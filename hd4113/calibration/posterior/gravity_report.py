"""Summarize new production draws, check every selected state and reconstruct the linear parameters."""
import argparse
import json
import numpy as np
from gravity import BASE, make, JD
from report import summary, neff, chains, reconstruct, MAIN, sensitivity
from diagnostics import elements


def analyze(case):
    dst = BASE / case
    p, lp, acc = chains("gravity/" + case)
    model = make(case)
    hip = case != "nohip"
    if not np.all(np.isfinite(lp)):
        raise RuntimeError("Invalid posterior score")
    m, n = lp.shape
    flat = p[:, ::20].reshape(-1, 24)
    sc = lp[:, ::20].ravel()
    rng = np.random.default_rng(411324)
    compact, linear = reconstruct(model, flat, sc, hip, rng)
    compact["chain"] = np.repeat(np.arange(m), n // 20)
    compact["step"] = np.tile(2000 + np.arange(0, n, 20), m)
    np.savez_compressed(dst / "joint_draws.npz", **compact)
    if case == "global":
        out = {}
        for i in range(m):
            values, _ = reconstruct(model, p[i], lp[i], hip, rng)
            for k, v in values.items():
                if k not in out:
                    out[k] = np.empty((m, n))
                out[k][i] = v
        for k in out:
            if k in linear:
                out[k][:, ::20] = compact[k].reshape(m, -1)
            np.testing.assert_allclose(out[k][:, ::20].ravel(), compact[k], rtol=1e-12)
        out["log_marginal_posterior"] = lp
        out["chain"] = np.broadcast_to(np.arange(m)[:, None], (m, n))
        out["step"] = np.broadcast_to(2000 + np.arange(n), (m, n))
        if not all(np.isfinite(v).all() for v in out.values()):
            raise RuntimeError("Invalid state")
        np.savez_compressed(dst / "full_posterior.npz", **out)
    else:
        out = elements(p, JD)
        if not hip:
            del out["J_Hip"]
        out.update({k: compact[k].reshape(m, -1) for k in linear})
        out["log_marginal_posterior"] = lp
    branches = {}
    for key, mask in [
        ("mutual_gt90", out["mutual"] > 90),
        ("i_b_gt90", out["i_b"] > 90),
        ("i_C_gt90", out["i_C"] > 90),
        ("P_C_gt300", out["P_C"] > 300),
    ]:
        branches[key] = dict(
            rate=float(mask.mean()),
            by_run=mask.reshape(4, -1).mean(1).tolist(),
            ess=neff(mask.astype(float)) if mask.any() and not mask.all() else None,
        )
    print(case, "accept", acc.mean(0), "mutual >90", branches["mutual_gt90"], flush=True)
    stats = {}
    for key, arr in out.items():
        if key in ("chain", "step", "node_b_360"):
            continue
        stats[key] = summary(arr)
        if key in MAIN + ["J_Hip", "parallax", "star", "e_b"]:
            print(key, np.round(stats[key]["q"], 4), round(stats[key]["rhat"], 5), flush=True)
    diagnostics = {}
    for label, keys in [("orbital", [k for k in stats if k not in linear]), ("linear", linear)]:
        diagnostics[label] = {
            k: f(stats[name][k] for name in keys)
            for k, f in [("rhat", max), ("bulk", min), ("tail", min)]
        }
    print(diagnostics, flush=True)
    results = dict(
        case=case,
        shape=p.shape,
        discarded=2000,
        accept=acc.tolist(),
        branches=branches,
        diagnostics=diagnostics,
        stats=stats,
        linear=linear,
        linear_stride=1 if case == "global" else 20,
    )
    (dst / "posterior.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


def sensitivity_run(case):
    # These ratios are relative to the same observations and share the same integration measure.
    # For changed frame widths and fixed image covariance the omitted normalizations are constants.
    dst = BASE / case
    p, lp, _ = chains("gravity/" + case)
    x = p[:, ::20].reshape(-1, 24)
    score = lp[:, ::20].ravel()
    vals = elements(x, JD)
    w = {
        "reference": np.zeros(len(x)),
        "uniform_period": np.log(vals["P_C"]),
        "uniform_i_b": -np.log(np.sin(np.radians(vals["i_b"]))),
        "tighter_star": -0.5 * ((vals["star"] - 1.05) ** 2) * (0.04 ** -2 - 0.07 ** -2),
    }
    if case == "global":
        for variant in ["wide", "local", "raw"]:
            w[variant] = make(variant)(x) - score
        w["hip_jitter_lt1"] = -0.5 * vals["J_Hip"] ** 2 * (1 - 2.16 ** -2)
    for f in [0.05, 0.1]:
        w[f"floor_{f}"] = make(case, floor=f)(x) - score
    res = {k: sensitivity(vals, a) for k, a in w.items()}
    (dst / "sensitivity.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    for k, s in res.items():
        print(
            k,
            round(s["weight_ess"]),
            np.round(
                [s[a][2] for a in ["i_b", "m_b", "P_C", "m_C", "i_C", "mutual"]] + [s["mutual_gt90"]],
                3,
            ),
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["global", "nohip", "local", "wide"])
    parser.add_argument("--sensitivity", action="store_true")
    args = parser.parse_args()
    (sensitivity_run if args.sensitivity else analyze)(args.case)
