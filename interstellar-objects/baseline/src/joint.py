# Independent differential corrections for short segments using DE440s planet positions.
from ground import *
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from jplephem.spk import SPK
import requests

MU = K * np.array(
    [
        1,
        1 / 6023600,
        1 / 408523.7,
        1 / 328900.56,
        1 / 3098708.0,
        1 / 1047.3486,
        1 / 3497.90,
        1 / 22902.98,
        1 / 19412.2,
    ]
)


def planets(t):
    p = Path("cache/de440s.bsp")
    if not p.exists():
        r = requests.get(
            "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp", timeout=210
        )
        r.raise_for_status()
        p.write_bytes(r.content)
    s = SPK.open(str(p))
    t = np.asarray(t)
    b = np.stack(
        [
            s[0, i].compute(t + jd0).T / 149597870.7
            for i in [10, 1, 2, 3, 4, 5, 6, 7, 8]
        ],
        axis=1,
    )
    s.close()
    return CubicSpline(t, b)


def fit_joint(id, g, initial):
    m, F, obs, ref = make(id)
    ng = len(g)
    if ng:
        val = g[["tdb", "ox", "oy", "oz", "ux", "uy", "uz"]].to_numpy()
        obs = np.vstack(
            [
                obs,
                rows(
                    val[:, 0] - m,
                    val[:, 1:4],
                    val[:, 4:7],
                    F,
                    np.tile(np.eye(2) * 800**2, (ng, 1, 1)),
                ),
            ]
        )
    tt = obs[:, 0]
    J = planets(np.arange(m - 10, m + 10, 0.25))
    W = np.linalg.cholesky(obs[:, [6, 7, 7, 8]].reshape(-1, 2, 2)).transpose(0, 2, 1)
    # Barycentric initial conditions at the nominal central emission time. Fit true Cartesian components.
    z = calc(obs, ref, np.array([[np.log(initial[0]), initial[1]]]))[0]
    p0 = z[4:10].reshape(2, 3) @ F.T
    te = m - initial[0] / 173.14463267424
    sun = np.stack([J(te)[0], J(te, 1)[0]])
    O = obs[:, 1:4] @ F.T + J(tt + m)[:, 0]

    def rhs(t, y):
        d = J(t + te) - y[:3]
        return np.r_[y[3:], (d.T @ (MU / (np.sum(d * d, axis=1) ** 1.5)))]

    def residual(s, raw=False):
        y = s.reshape(2, 3) + sun
        spans = [
            solve_ivp(
                rhs,
                (0, b),
                y.ravel(),
                method="DOP853",
                rtol=5.0e-12,
                atol=3.0e-14,
                dense_output=True,
            ).sol
            for b in (min(-0.05, tt.min() - 0.1), max(0.05, tt.max() + 0.1))
        ]
        t = tt.copy()
        for _ in range(3):
            r = -O.copy()
            for sol, idx in zip(spans, [t < 0, t >= 0]):
                if idx.any():
                    r[idx] += sol(t[idx])[:3].T
            t = tt + (m - te) - np.linalg.norm(r, axis=1) / 173.14463267424
        du = r @ F
        res = mas * du[:, :2] / du[:, 2:] - obs[:, 4:6]
        if raw:
            return res
        return np.einsum("ijk,ik->ij", W, res).ravel()

    optz = least_squares(
        residual, p0.ravel(), x_scale="jac", max_nfev=200, ftol=2e-9, xtol=1e-12
    )
    p, v = optz.x.reshape(2, 3)

    def energy(p, v):
        return (np.sum(v**2, axis=-1) - 2 * K / np.linalg.norm(p, axis=-1)) * kms**2

    rng = np.random.default_rng(4509)
    u, l, vt = np.linalg.svd(optz.jac, full_matrices=False)
    mc = optz.x + (rng.standard_normal((20000, 6)) / l) @ vt
    e = energy(p, v)
    q = np.percentile(energy(mc[:, :3], mc[:, 3:]), [2.5, 97.5])
    rms_g = (
        np.sqrt((residual(optz.x, True)[-ng:] ** 2).sum(axis=1).mean()) / 1000
        if ng
        else np.nan
    )
    return [
        id,
        ng,
        te,
        *optz.x,
        2 * optz.cost,
        len(tt) * 2 - 6,
        e,
        *q,
        -K * kms**2 / e,
        rms_g,
        optz.status,
    ]


def single(args):
    id, g, v = args
    return fit_joint(id, g, v)


if __name__ == "__main__":
    init()
    ans = []
    jobs = []
    a = pd.read_csv(R / "ground_followup.csv", dtype={"tag": str, "station": str})
    aa = a[a.reduced < 3]
    for id, g in aa.groupby("source_id"):
        z = g.iloc[0]
        jobs.append((id, g, [z.rho, z.vr]))
    o = pd.read_csv(R / "orbits--fine.csv")
    for row in o.query(
        "(n_sm>=3 and chi2<3*dof and dchi_bound>9) or n_sm>=10"
    ).itertuples():
        m, F, obs, ref = make(row.source_id)
        v = (np.array([row.vx, row.vy, row.vz]) @ F - ref[3:6])[2] * kms
        jobs.append((row.source_id, [], [(m - row.emit_tdb) * 173.14463267424, v]))
    with mp.get_context("fork").Pool(4) as pool:
        for r in pool.imap(single, jobs):
            ans.append(r)
            print(r[0], r[1], r[9:], flush=True)
    a = pd.DataFrame(
        ans,
        columns="source_id n_ground emit_tdb x y z vx vy vz chi2 dof E2 E2lo E2hi sma_au ground_rms_arcsec status".split(),
    )
    a.to_csv(R / "joint.csv", index=False)
