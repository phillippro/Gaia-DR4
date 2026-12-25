"""Screen variable reference stars and repeat the conditional attribution tests.

Look for aliases at the dates of Gaia spectroscopy. Periodogram maxima are
controls, not detections. A published Gaia astrometric orbit on the reference
can be a nuisance signal even without a published Gaia RVS orbit.
"""
import numpy as np
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

from inventory import read, save
from orbits import EPOCH, TAU, ordinary_rv, projected, solve
from queries import catalog
from rv_archive import RV_OUTLIER, get


def linear(t, p):
    a = TAU * t / p
    return np.column_stack([np.ones(len(t)), np.cos(a), np.sin(a)])


def gls(t, y, s):
    v = LombScargle(t, y, s)
    df = 1.0 / np.ptp(t) / 12.0
    freq = np.arange(1.0 / 3000.0, 2.0, df)
    grid = v.power(freq, method="fast", assume_regular_frequency=True)
    k = np.argmax(grid)
    f = minimize_scalar(
        lambda x: -v.power(x, method="chi2"),
        method="bounded",
        bounds=(max(freq[0], freq[k] - df), min(2.0, freq[k] + df)),
        options={"xatol": 1.0e-12},
    )
    p = 1.0 / f.x
    b, r, c = solve(linear(t, p), y, s)
    return dict(scan_d=p, power=-f.fun, K_circular=np.linalg.norm(b[1:]), scan_chi=r @ r)


def main():
    d = get()
    d = d[
        d.rv_validity_flag
        & d.radial_velocity.notna()
        & (d.radial_velocity_error > 0)
        & ~d.outlier_status.isin(RV_OUTLIER)
        & ~d.rv_assumed_sb2.fillna(False)
    ]
    cat = catalog()
    nss = read("input/nss.csv")
    diff = read("input/prior_relative_shapes.csv")
    rows = []
    raw = []
    effects = []
    for r in read("results/gaia_controls.csv"):
        if r["selection"] != "trim" or float(r["jitter_kms"]) != 0.5 or int(r["n"]) < 7:
            continue
        sid = r["source_id"]
        q = d[d.source_id == sid]
        assert len(q) == int(r["n"])
        t = q.obs_time_rv.to_numpy() - EPOCH
        y = q.radial_velocity.to_numpy()
        s = np.hypot(q.radial_velocity_error.to_numpy(), 0.5)
        orb = next(
            (
                x
                for typ in ["AstroSpectroSB1", "Orbital", "OrbitalAlternative"]
                for x in nss
                if x["source_id"] == sid and x["solution_type"] == typ
            ),
            None,
        )
        basic = dict(
            owner=sid,
            name=r["name"],
            n=len(t),
            jitter_kms=0.50,
            chi_const=float(r["chi"]),
            **gls(t, y, s)
        )
        priors = {}
        if orb:
            p, e, tp, w = [
                float(orb[k]) for k in ["period", "eccentricity", "t_periastron", "arg_periastron"]
            ]
            priors["catalogue phase"] = np.column_stack(
                [np.ones(len(t)), ordinary_rv(t, p, e, tp, np.radians(w))]
            )
            priors["circular at catalogue period"] = linear(t, p)
            basic.update(solution=orb["solution_type"], period_d=p, period_se=orb["period_error"])
        if not priors:
            rows.append(basic)
            continue
        for kind, X in priors.items():
            b, z, V = solve(X, y, s)
            chi = z @ z
            m = np.linalg.norm(b[1:])
            se = np.sqrt(b[1:] @ V[1:, 1:] @ b[1:]) / m
            scale = max(1.0, np.sqrt(chi / (len(t) - len(b))))
            full = y - X @ b
            omit = []
            for k in range(len(y)):
                keep = np.arange(len(y)) != k
                coef, error, cov = solve(X[keep], y[keep], s[keep])
                omit.append(np.linalg.norm(coef[1:]))
            meta = dict(
                **basic,
                kind=kind,
                chi_after=chi,
                rms_after=np.std(full),
                K=m,
                se_scaled=se * scale,
                omit_min=min(omit),
                omit_max=max(omit),
                mean=b[0],
                gain=basic["chi_const"] - chi
            )
            rows.append(meta)
            for k, row in enumerate(q.itertuples()):
                raw.append(
                    dict(
                        owner=sid,
                        name=r["name"],
                        kind=kind,
                        period_d=p,
                        time=t[k],
                        phase=(t[k] / p) % 1,
                        obs=y[k],
                        error=s[k],
                        prediction=y[k] - full[k],
                        resid=full[k],
                    )
                )
            if r["orbit_table_d"]:
                continue
            for a in diff:
                if a["companion_id"] != sid:
                    continue
                P, ee, ph = [float(a[k]) for k in ["grid_day", "ecc", "phase"]]
                c = -np.array([float(a[k]) for k in "AFBG"])
                sig, K = projected(c, t, P, ee, ph, float(cat[sid]["parallax"]))
                _, res, _ = solve(X, sig, s)
                gain = (res @ res) - 2.0 * abs(z @ res)
                effects.append(
                    dict(
                        **meta,
                        target_id=a["source_id"],
                        target=a["name"],
                        window=a["window"],
                        trial_d=P,
                        trial_K=K,
                        conditional_cost=gain,
                        empirical_cost=gain / scale ** 2
                    )
                )
    save("results/control_periods.csv", rows)
    save("results/control_phases.csv", raw)
    save("results/control_adjusted.csv", effects)


if __name__ == "__main__":
    main()
