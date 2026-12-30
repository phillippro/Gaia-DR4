"""RV compatibility at nominal dark-companion orbit. Fit gamma and compare both free nodes."""

from search_ns import *
from reduce import btime
from scipy.optimize import least_squares


def rvdata():
    v = pd.read_csv("cache/rv_parsed.csv")
    v = v[
        v.rv_validity_flag
        & (v.radial_velocity_error > 0)
        & np.isfinite(v.radial_velocity + v.obs_time_rv + v.radial_velocity_error)
    ].copy()
    v["btjd"] = btime(v.obs_time_rv)
    assert not v.duplicated(["source_id", "transit_id"]).any()
    return v.sort_values("btjd")


def kepler(M, e):
    E = M + np.sign(np.sin(M)) * 0.85 * e
    for _ in range(8):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def shape(t, P, e, w, tp):
    E = kepler(2 * np.pi * (t - tp) / P, e)
    return (
        (np.cos(E) - e) * np.cos(w) - np.sqrt(1 - e * e) * np.sin(E) * np.sin(w)
    ) / (1 - e * np.cos(E)) + e * np.cos(w)


def K(r):
    return (
        (r.m2**3 / (r.m1 + r.m2) ** 2 / (1.036149e-7 * r.P)) ** (1 / 3)
        * np.sin(np.deg2rad(r.i))
        / np.sqrt(1 - r.e**2)
    )


def validate(r, rv):
    v = rv[rv.source_id == r.source_id]
    z = dict(
        source_id=r.source_id,
        origin=r.origin,
        primary=r.preferred,
        active=r.active,
        n_RV=len(v),
        K_dark=K(r),
    )
    if len(v) < 2:
        return z
    t, y, s = [
        v[k].to_numpy() for k in ["btjd", "radial_velocity", "radial_velocity_error"]
    ]
    err = np.hypot(s, 2.0)
    x = shape(t, r.P, r.e, np.deg2rad(r.w), r.tp)

    def ss(a):
        m = y - a * x
        return np.sum(((m - np.average(m, weights=err**-2)) / err) ** 2)

    ab = [K(r)] if r.rv else [K(r), -K(r)]
    chi, amp = min((ss(a), a) for a in ab)
    X = np.column_stack([np.ones(len(y)), x]) / err[:, None]
    fit = np.linalg.lstsq(X, y / err, rcond=None)[0]
    z.update(
        sigma_RV=np.std(y),
        med_err=np.median(s),
        branch=int(amp < 0),
        K_free=fit[1],
        K_sig=np.sqrt(np.linalg.pinv(X.T @ X)[1, 1]),
        chi_fixed=chi,
        chi_const=ss(0),
        chi_free=ss(fit[1]),
        delta_chi_const=chi - ss(0),
    )
    return z


if __name__ == "__main__":
    v = rvdata()
    d = pd.DataFrame([validate(r, v) for r in cohort().itertuples()])
    d.to_csv(out / "rv_check.csv", index=False, float_format="%.10g")
    print(d[d.active & (d.n_RV >= 8)].round(2).to_string(index=False))
