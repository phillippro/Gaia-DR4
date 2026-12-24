"""Verify the held-out subsets and independently replay retained likelihoods."""
import json
import numpy as np
from secular import OUT, sha, take
from holdout import setup
from astrometry import structure
from imaging import comparison
from gravity import arrays
from gravity_checks import evaluate


def result(case, rows, meta):
    folder = OUT / case
    with np.load(folder / "joint_draws.npz") as z:
        d = {k: z[k] for k in z.files}
    manifest = json.loads((folder / "manifest.json").read_text())
    assert all(sha(folder / key) == v for key, v in manifest["hashes"].items())
    model = setup(case)
    import hashlib

    assert hashlib.sha256(model.rows.tobytes()).hexdigest() == manifest["model_hash"]
    assert model.meta["input_sha256"] == manifest["input"]["input_sha256"]
    for i in range(4):
        with np.load(folder / f"production{i}.npz") as a:
            p, lp = a["p"], a["lp"]
        np.testing.assert_allclose(model(p.reshape(-1, 24)), lp.ravel(), rtol=0.0, atol=1.0e-7)
    stats = json.loads((folder / "stats.json").read_text())
    out = dict(
        max_rhat=max(v["rhat"] for v in stats.values()),
        min_bulk=min(v["bulk"] for v in stats.values()),
        min_tail=min(v["tail"] for v in stats.values()),
        i_C=stats["i_C"]["q"],
        m_C=stats["m_C"]["q"],
        mutual=stats["mutual"]["q"],
        p_retro=float(np.mean(d["mutual"] > 90.0)),
        SPHERE=comparison(d),
    )
    if case != "nosp":
        h = rows[rows[:, 1] == 2]
        out["hip"] = structure(take(d, slice(None, None, 4)), h, meta)["all"]
        print(
            case,
            "i_C",
            out["i_C"][2],
            "Hipparcos",
            out["hip"]["cross"],
            out["hip"]["cross_sd"],
            flush=True,
        )
    else:
        out["residuals"] = evaluate(take(d, slice(None, None, 4)), "global")
        print(case, "Hipparcos", out["residuals"]["groups"]["Hipparcos"], flush=True)
    return out


def main():
    rows, meta, _ = arrays()
    results = {case: result(case, rows, meta) for case in ["sp15", "sp16", "nosp", "anchor2"]}
    (OUT / "holdouts.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
