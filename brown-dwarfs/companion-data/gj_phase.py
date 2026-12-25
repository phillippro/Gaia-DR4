"""Test the GJ 1048 B velocity mismatch over a resolution element and all phases."""
import numpy as np

from gj_joint import GJ, gaia_peak, observed
from inventory import save
from orbits import projected, xy
from pair import Projection, absolute
from rv1510 import rv_chi


def run():
    peak = gaia_peak(GJ)
    p, e, ph, plx, span = map(
        float, [peak[k] for k in ["grid_day", "ecc", "phase", "parallax_mas", "span_d"]]
    )
    C = np.array([float(peak[k]) for k in "AFBG"])
    t, y, err = [x[:-1] for x in observed()]
    proj = Projection(*absolute(GJ))
    z = np.arange(2048) / 2048.0
    nominal = np.argmin(abs(z - ph))
    rows = []
    for k in np.linspace(-0.5, 0.5, 201):
        per = 1.0 / (1.0 / p + k / span)
        trial, K = projected(C, t[None, :], per, e, z[:, None], plx)
        a, b = xy(proj.t[None, :], per, e, z[:, None])
        w = a * (C[0] * proj.u + C[2] * proj.v) + b * (C[1] * proj.u + C[3] * proj.v)
        gain = proj.gain(w)
        for jit in (0.0, 0.5):
            s = np.hypot(err, jit)
            null, _ = rv_chi(y, s)
            a, b = [rv_chi(y, s, trial * sgn)[0] - null for sgn in (1.0, -1.0)]
            cost = np.minimum(a, b)
            m = np.argmin(cost)
            q = np.argmax(gain - cost)
            rows.append(
                dict(
                    delta_res=k,
                    period_d=per,
                    ecc=e,
                    K=K,
                    jitter=jit,
                    fixed_cost=cost[nominal],
                    gaia_fixed=gain[nominal],
                    phase_min=cost[m],
                    best_phase=z[m],
                    gaia_at_rv_min=gain[m],
                    rv_mean_likelihood=0.5 * (np.exp(-0.5 * a) + np.exp(-0.5 * b)).mean(),
                    joint_best_score=gain[q] - cost[q],
                    joint_best_gaia=gain[q],
                    joint_best_rv_cost=cost[q],
                    joint_best_phase=z[q],
                )
            )
    save("results/gj_phase.csv", rows)
    for jit in [0.0, 0.5]:
        r = [x for x in rows if x["jitter"] == jit]
        print(jit, min(r, key=lambda x: x["phase_min"]), max(x["joint_best_score"] for x in r))


if __name__ == "__main__":
    run()
