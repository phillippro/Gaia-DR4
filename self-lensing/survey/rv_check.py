"""BH38: explicitly optional sensitivity test using rejected RVS points."""

from astropy.io import fits
from astropy.time import Time
from scipy.optimize import least_squares

from orbit import *
from search import simulate
from signals import Series

SID = 4477619404565816448


def fit():
    d = fits.getdata(base / "inputs/bh38_rv.fits")
    assert (d["source_id"] == SID).all() and not d["rv_validity_flag"].any()
    t = (
        Time(
            d["obs_time_rv"].astype(float) + 2455197.5, format="jd", scale="tcb"
        ).tdb.jd
        - 2457000
    )
    y = d["radial_velocity"].astype(float)
    err = d["radial_velocity_error"].astype(float)
    # primary RV = gamma - K sin(2pi(t-tc)/P) at inferior conjunction of companion
    p0 = 1.312553

    def res(x):
        p, tc, k, g = x
        return (g - k * np.sin(2 * np.pi * (t - tc) / p) - y) / np.hypot(err, 7.0)

    m = min(
        [
            least_squares(
                res,
                [p0, t0, 380.0, -50.0],
                loss="soft_l1",
                bounds=([1.312, 934.0, 200.0, -250.0], [1.313, 939.0, 510.0, 200.0]),
            )
            for t0 in np.linspace(936, 937.35, 7)
        ],
        key=lambda z: z.cost,
    )
    cov = np.linalg.inv(m.jac.T @ m.jac) * max(1.0, 2 * m.cost / (len(t) - 4))
    return m.x, cov, len(t), mad0(m.fun)


def mad0(r):
    return np.median(abs(r - np.median(r))) * 1.4826


if __name__ == "__main__":
    val, cov, nt, scatter = fit()
    rng = np.random.default_rng(2238)
    n = 32768
    p, tc, k, g = rng.multivariate_normal(val, cov, size=n).T
    i = np.radians(rng.normal(95.0, 5.0, n))
    m1 = rng.normal(0.90, 0.09, n)
    r1 = 0.885 * (m1 / 0.9) ** 0.8
    fm = 1.036149e-7 * p * k**3 / np.sin(i) ** 3
    m = fm.copy()
    for k1 in range(38):
        m = (fm * (m + m1) ** 2) ** (1 / 3)
    a = 215.032 * ((m1 + m) * (p / 365.25) ** 2) ** (1 / 3)
    b = abs(np.cos(i)) * a / r1
    tau = p / (2 * np.pi) * r1 / a
    re = np.sqrt(8.490e-6 * m * a * np.sin(i)) / r1
    x = np.c_[p, tc, b, tau, 2e6 * re**2 / (1 - 0.5 / 3), 2e6 * re**2, re, np.zeros(n)]
    x = x[b < 1]
    dur = duration(x) * 24
    data = Series(SID, np.median(dur), val[0])
    gh, th = data.hits(x)
    hit = gh | th
    a = rng.permutation(x[hit])
    result = simulate(data, a[:128], a[128:384], rng)
    info = dict(
        source_id=SID,
        rv_flagged=nt,
        rv_accepted=0,
        p=val[0],
        sp=cov[0, 0] ** 0.5,
        tc=val[1],
        stc=cov[1, 1] ** 0.5,
        K=val[2],
        gamma=val[3],
        mad_normalized=scatter,
        m2=np.median(m),
        p_cross=len(x) / n,
        p_g=gh.sum() / n,
        p_t=th.sum() / n,
        p_both=(gh & th).sum() / n,
        median_hours=np.median(dur),
        **result,
    )
    print(info)
    pd.DataFrame([info]).to_csv(base / "results/bh38_sensitivity.csv", index=False)
