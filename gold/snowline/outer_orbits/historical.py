"""Add the earlier position to independent Gaia and RV samples. Compare frame floors."""
import argparse
from pathlib import Path
import numpy as np

from kepler_fit import INPUT, OUT, HD, Target
from orbit_checks import weights, sensitivity
from forecast_rv import get_draws
from posterior import derive, write


def run(folder, lib, out):
    results = []
    for hd in HD:
        b = get_draws(folder, "updated_gaia", hd)
        t = Target(hd, lib, hires="full", mode="gaia")
        p = np.vstack(b)
        rng = np.random.default_rng([2026122419, hd])
        host = rng.normal(t.h.mass_c, t.h.mass_err_c, len(p))
        values = dict(e=p[:, 1], **derive(p, host))
        base = t.evaluate(p)[:, 1]
        repetitions = np.repeat(np.arange(len(b)), [len(q) for q in b])
        for frame in (0.0, 0.05, 0.1, 0.2):
            j = Target(hd, lib, hires="full", frame=frame)
            ll = j.evaluate(p)[:, 1] - base
            for ix in [-1] + list(range(len(b))):
                pick = (repetitions == ix) if ix >= 0 else np.ones(len(p), bool)
                v = {k: a[pick] for k, a in values.items()}
                a = dict(hd=hd, frame=frame, replicate=ix, n=int(pick.sum()))
                row = sensitivity(p[pick], v, weights(ll[pick]), "add_Hipparcos", a)
                results.append(row)
                if ix < 0:
                    print(
                        hd,
                        frame,
                        *(
                            round(row[key], 5)
                            for key in (
                                "ess_fraction",
                                "largest",
                                "period_yr_p50",
                                "e_p50",
                                "mj_p50",
                                "in_both",
                            )
                        ),
                        flush=True
                    )
    write(results, "history", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    p.add_argument("--out", type=Path, default=OUT)
    run(**vars(p.parse_args()))
