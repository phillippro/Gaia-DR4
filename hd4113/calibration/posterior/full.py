"""Export the unthinned joint posterior, with chain and step indices."""
import json

import numpy as np

from model import DIR, Model, data
from report import chains, reconstruct, summary


def main():
    folder = DIR / "shared"
    mod = Model(data())
    p, lp, _ = chains("shared")
    m, n = lp.shape
    rng = np.random.default_rng(411325)
    if n % 20:
        raise ValueError("Expected an integer number of compact subsets per chain")
    out = {}
    for chain in range(m):
        values, linear = reconstruct(mod, p[chain], lp[chain], True, rng)
        for k, v in values.items():
            if k not in out:
                out[k] = np.empty((m, n))
            out[k][chain] = v
    # Preserve the exact conditional realizations already used for the checks.
    with np.load(folder / "joint_draws.npz") as compact:
        for k, v in out.items():
            ref = compact[k].reshape(m, -1)
            if k in linear:
                v[:, ::20] = ref
            else:
                np.testing.assert_allclose(v[:, ::20], ref, rtol=1e-12)
    out["log_marginal_posterior"] = lp
    out["chain"] = np.broadcast_to(np.arange(m)[:, None], lp.shape)
    out["step"] = np.broadcast_to(2000 + np.arange(n), lp.shape)
    if not all(np.isfinite(v).all() for v in out.values()):
        raise ValueError("Non-finite posterior sample")
    np.savez_compressed(folder / "full_posterior.npz", **out)
    stats = {k: summary(out[k]) for k in linear}
    (folder / "full_linear.json").write_text(json.dumps(stats, indent=2, allow_nan=False) + "\n")
    print(
        m,
        n,
        "Rhat",
        max(v["rhat"] for v in stats.values()),
        "bulk",
        min(v["bulk"] for v in stats.values()),
        "tail",
        min(v["tail"] for v in stats.values()),
    )


if __name__ == "__main__":
    main()
