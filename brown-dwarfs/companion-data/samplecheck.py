"""Check the RV-owning component for each Gaia difference-template maximum.

If all of a measured relative orbit is due to one dark perturbation,
the photocentre of that component follows its spectroscopic motion.
This is a conditional attribution test. Neither a miss nor a match in
the primary is interpreted as evidence for a satellite of the secondary.
"""
import numpy as np
from scipy.stats import chi2

from inventory import read, save
from orbits import EPOCH, projected
from queries import catalog
from rv_archive import RV_OUTLIER, get


def statistics(t, y, s):
    w = 1 / s ** 2

    def center(a):
        return a - np.average(a, weights=w)

    z = center(y)
    v = center(t)
    d = v @ (v * w)
    chi = z @ (z * w)
    cross = v @ (z * w)
    return dict(
        expected_snr=np.sqrt(d),
        chi_const=chi,
        dof=len(y) - 1,
        p_const=chi2.sf(chi, len(y) - 1),
        best_sign=1 if cross > 0 else -1,
        delta_chi_fixed=d - 2.0 * abs(cross),
        scale_best=cross / d if d > 0 else "",
        scale_se=1.0 / np.sqrt(d) if d > 0 else "",
        free_gain=cross ** 2 / d if d > 0 else 0.0,
    )


def run():
    cat = catalog()
    rv = get()
    rv = rv[rv.rv_validity_flag & rv.radial_velocity.notna() & (rv.radial_velocity_error > 0)]
    rvs = {r["source_id"]: r for r in read("results/gaia_rv.csv")}
    checks = []
    summary = []
    for sid, g in rv.groupby("source_id"):
        r = rvs[sid]
        if r["single_method"] != "1" or len(g) < 4:
            continue
        for flag, j in [("valid", 0.0), ("trim", 0.0), ("trim", 0.5), ("trim", 1.0)]:
            q = g if flag == "valid" else g[~g.outlier_status.isin(RV_OUTLIER)]
            q = q[~q.rv_assumed_sb2.fillna(False)] if flag == "trim" else q
            if len(q) < 4:
                continue
            y = q.radial_velocity.to_numpy()
            err = np.hypot(q.radial_velocity_error.to_numpy(), j)
            m = np.average(y, weights=err ** -2)
            x = np.sum(((y - m) / err) ** 2)
            summary.append(
                dict(
                    source_id=sid,
                    name=r["name"],
                    role=r["role"],
                    selection=flag,
                    jitter_kms=j,
                    orbit_table_d=r["rvs_orbit_d"],
                    n=len(y),
                    span_d=np.ptp(q.obs_time_rv.to_numpy()),
                    mean=m,
                    rms=np.std(y),
                    peak_to_peak=np.ptp(y),
                    median_err=np.median(err),
                    chi=x,
                    dof=len(y) - 1,
                    p_const=chi2.sf(x, len(y) - 1),
                )
            )
    save("results/gaia_controls.csv", summary)
    for r in read("input/prior_relative_shapes.csv"):
        s1, s2 = r["source_id"], r["companion_id"]
        p, e, ph = [float(r[k]) for k in ("grid_day", "ecc", "phase")]
        coeff = np.array([float(r[x]) for x in "AFBG"])
        assert abs(np.linalg.norm(coeff.reshape(2, 2), 2) - float(r["axis_mas"])) < 2.0e-6
        for role, sid in [("target", s1), ("reference", s2)]:
            g = rvs[sid]
            if int(g["valid"]) < 4:
                continue
            plx = float(cat[sid]["parallax"] or 0.0)
            if plx <= 0:
                continue
            z = rv[rv.source_id == sid]
            for flag, j in [("valid", 0.0), ("trim", 0.0), ("trim", 0.5), ("trim", 1.0)]:
                q = (
                    z
                    if flag == "valid"
                    else z[(~z.outlier_status.isin(RV_OUTLIER)) & ~z.rv_assumed_sb2.fillna(False)]
                )
                if len(q) < 4:
                    continue
                d = q.obs_time_rv.to_numpy() - EPOCH
                pred, k = projected(coeff if role == "target" else -coeff, d, p, e, ph, plx)
                y = q.radial_velocity.to_numpy()
                err = np.hypot(q.radial_velocity_error.to_numpy(), j)
                valid = g["single_method"] == "1" and not g["rvs_orbit_d"]
                stats = statistics(pred, y, err)
                if not valid:
                    stats = {"expected_snr": stats["expected_snr"]}
                use = (
                    "conditional"
                    if valid
                    else "spectroscopic orbit"
                    if g["rvs_orbit_d"]
                    else "combined CCF"
                )
                checks.append(
                    dict(
                        target_id=s1,
                        reference_id=s2,
                        target=r["name"],
                        owner=sid,
                        rv_name=g["name"],
                        assigned=role,
                        window=r["window"],
                        period_d=p,
                        e=e,
                        phase=ph,
                        axis_mas=r["axis_mas"],
                        clipped=r["at_cap"],
                        plx_mas=plx,
                        matched=r["matched"],
                        K_dark=k,
                        range_kms=np.ptp(pred),
                        selection=flag,
                        jitter_kms=j,
                        n=len(q),
                        method=g["single_method"],
                        use=use,
                        **stats
                    )
                )
    save("results/attribution_survey.csv", checks)


if __name__ == "__main__":
    run()
