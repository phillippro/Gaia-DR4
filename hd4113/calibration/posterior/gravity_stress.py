"""Cross-check prior posterior predictions and allow a coherent Hipparcos displacement."""
import json
import numpy as np
from scipy.special import logsumexp
from gravity import BASE, arrays, make, JD, DATES, XY
from model import Model, MASS_RATIO
from diagnostics import elements
from predictive import orbit
from report import chains, reconstruct, sensitivity, LEVELS


def weighted(x, w):
    i = np.argsort(x)
    return np.interp(LEVELS, np.cumsum(w[i]), x[i]).tolist()


def main():
    res = {}
    p, lp, _ = chains("gravity/nohip")
    x = p[:, ::20].reshape(-1, 24)
    sc = lp[:, ::20].ravel()
    arr = arrays("global")
    sd = np.array(arr[1]["tie"]["sigma"])
    rng = np.random.default_rng(8312)
    res["wide_from_nohip"] = sensitivity(elements(x, JD), Model(arr, inflate=4, state_jd=JD)(x) - sc)
    for f in [2.0, 5.0, 10.0]:
        # Gaussian offset per coordinate at J1991.25, common to all abscissae.
        # Hipparcos jitter in the no-Hip chains was drawn from its prior.
        mod = Model(arr, inflate=np.hypot(sd, [f, f, 0.0, 0.0, 0.0]) / sd, state_jd=JD)
        v = mod(x)
        d, _ = reconstruct(mod, x, v, True, rng)
        logw = v - sc
        w = np.exp(logw - logsumexp(logw))
        s = sensitivity(d, logw)
        for key in ["frame_E", "frame_N", "J_Hip"]:
            s[key] = weighted(d[key], w)
        res[f"coherent_{f:g}mas"] = s
        print(
            "scale",
            f,
            "weight ESS",
            round(s["weight_ess"]),
            np.round(
                [s[k][2] for k in ["i_C", "m_C", "P_C", "mutual", "frame_E", "frame_N", "J_Hip"]], 3
            ),
            flush=True,
        )
    # This last diagnostic requires the original no-GRAVITY posterior.
    if (BASE.parent / "shared" / "production0.npz").is_file():
        p, lp, _ = chains("shared")
        x = p[:, ::20].reshape(-1, 24)
        sc = lp[:, ::20].ravel()
        mod = make("global_old")
        v = mod(x)
        d, _ = reconstruct(mod, x, v, True, rng)
        s = sensitivity(d, v - sc)
        w = np.exp(v - sc - logsumexp(v - sc))
        b = orbit(d, "b", DATES)[0] * (d["m_b"] / (d["star"] * MASS_RATIO + d["m_b"]))[:, None]
        pos = (orbit(d, "C", DATES)[0] - b) * d["parallax"][:, None]
        s["first_pa_deg"] = weighted(np.angle(pos[:, 0], deg=True), w)
        s["first_sep_mas"] = weighted(abs(pos[:, 0]), w)
        res["previous_fit_global_tie"] = s
        print(
            "Original with new tie",
            round(s["weight_ess"]),
            np.round(s["first_pa_deg"], 3),
            flush=True,
        )
    (BASE / "stress.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
