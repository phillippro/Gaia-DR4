"""Effect of a *provisional* 2006 UVES velocity on the GJ 1048 B time series."""
import numpy as np
from scipy.stats import qmc

from blake import GJ
from inventory import read, save
from power import MSEL, PSEL, metrics, semiamplitude, units


def main():
    base = [r for r in read("results/blake_times.csv") if r["source_ids"] == GJ]
    # Published HJD to two decimals, used as-is. UVES BJD_TDB differs in
    # convention at a level well below what matters in the power experiment.
    rows = [
        dict(
            origin="Blake et al. 2010",
            date_jd=float(r["hjd"]),
            scale="HJD as published",
            rv_kms=float(r["rv_kms"]),
            sigma_kms=float(r["sigma_kms"]),
            status="published",
        )
        for r in base
    ]
    uv = next(r for r in read("results/uvextra_products.csv") if r["key"] == "gj1048")
    results = [
        r
        for r in read("results/uvextra_check.csv")
        if r["system"] == "gj1048" and r["subset"] == "all" and float(r["smooth_kms"]) == 2.0
    ]
    assert len(results) == 3
    median = lambda k: np.median([float(r[k]) for r in results])
    rows.append(
        dict(
            origin=uv["first_frame"],
            date_jd=float(uv["bjd_tdb"]),
            scale="BJD_TDB",
            rv_kms=median("rv"),
            sigma_kms=1.5,
            status="provisional, working uncertainty",
        )
    )
    save("results/gj_extended.csv", rows)
    val = lambda k: np.array([r[k] for r in rows])
    t = val("date_jd")
    t -= t[0]
    st = val("sigma_kms")
    cases = [
        ("no UVES", np.inf, median("rv")),
        ("main", 1.0, median("rv")),
        ("common zero", 0.0, median("rv")),
        ("skip tellurics", 1.0, median("no_atm")),
        ("transfer", 1.0, median("transfer_kms")),
    ]
    table = []
    for e in [0.0, 0.6]:
        u = qmc.Sobol(4, scramble=True, seed=36397 + int(e * 10)).random_base2(12)
        v = units(PSEL, t, e, u)
        for mass in [65.0, 82.0]:
            k = semiamplitude(PSEL[:, None], MSEL[None, :], mass)
            for desc, offset, rv in cases:
                for j in [0.0, 0.50]:
                    y = val("rv_kms")
                    y[-1] = rv
                    err = np.hypot(st, j)
                    err[-1] = np.hypot(err[-1], offset)
                    stats, fn = metrics(y, err)
                    pw, cdf = fn(v, k)
                    for a, p in enumerate(PSEL):
                        for b, m in enumerate(MSEL):
                            table.append(
                                dict(
                                    test=desc,
                                    n=stats["df"] + 1,
                                    jitter_kms=j,
                                    uv_offset_kms=offset,
                                    assumed_uv_rv_kms=rv,
                                    host_mj=mass,
                                    e_max=e,
                                    **stats,
                                    period_d=p,
                                    mass_mj=m,
                                    K_edge=k[a, b],
                                    power=pw[a, b],
                                    quiet_prob=cdf[a, b]
                                )
                            )
    save("results/gj_sensitivity.csv", table)


if __name__ == "__main__":
    main()
