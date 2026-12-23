from scan import *
import ctypes as ct, subprocess, multiprocessing as mp
from scipy.interpolate import CubicHermiteSpline
from scipy.special import logsumexp
from scipy.stats import qmc
from pathlib import Path
import os

mas = 206264806.24709636
K = 0.0002959122082855911
kms = 1731.4568368


def eph(s):
    a = table(s)
    return CubicHermiteSpline(a[0] - jd0, a[[2, 3, 4]].values, a[[5, 6, 7]].values)


def tdb(t):
    return Time(t + jd0, format="jd", scale="tcb").tdb.jd - jd0


def init():
    global ccd, bundles, gaia, lib
    ccd = pd.read_parquet(D / "ccd.parquet")
    ccd = ccd[ccd.astrometric_outcome_ccd == 1].copy()
    bundles = pd.read_csv(D / "linked.csv").sort_values("epoch")
    for a in [ccd, bundles]:
        a["t"] = tdb(a.epoch.values)
    gaia = eph("gaia_sun")
    ccd = {i: g for i, g in ccd.groupby("source_id")}
    bundles = {i: g for i, g in bundles.groupby("source_id")}
    Path("cache").mkdir(exist_ok=True)
    so = Path("cache/range.so")
    subprocess.run(
        [
            "g++",
            "-O3",
            "-std=c++17",
            "-shared",
            "-fPIC",
            str(base / "src" / "range.cpp"),
            "-o",
            str(so),
        ],
        check=True,
    )
    lib = ct.CDLL(str(so.resolve()))
    lib.calc.restype = None
    lib.calc.argtypes = [ct.c_int, ct.c_int] + [
        np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    ] * 4


def rows(t, P, U, F, C):
    w = U @ F
    xy = mas * w[:, :2] / w[:, 2:]
    inv = np.linalg.inv(C)
    return np.column_stack((t, P @ F, xy, inv[:, 0, 0], inv[:, 0, 1], inv[:, 1, 1]))


def make(id, sig=150, strict=False):
    b = bundles[id]
    a = ccd.get(id)
    v = vec(b.ra.values, b.dec.values)
    u = v.mean(0)
    u /= np.linalg.norm(u)
    east = np.cross([0.0, 0.0, 1.0], u)
    east /= np.linalg.norm(east)
    F = np.array([east, np.cross(u, east), u]).T
    mid = (b.t.min() + b.t.max()) / 2
    dt = b.t.values - mid
    rate = (v[-1] - v[0]) @ F / np.ptp(dt)
    ref = np.r_[gaia(mid) @ F, gaia(mid, 1) @ F, rate[:2]]
    # SM belongs to a different CCD from AF. Downweight preliminary pointing and float32 rounding.
    obs = rows(dt, gaia(b.t.values), v, F, np.tile(np.eye(2) * sig**2, (len(b), 1, 1)))
    if a is not None:
        if strict:
            a = a[a.astrometric_outcome_transit == 1]
        if len(a):
            # rotate RA*,Dec basis into local gnomonic tangent coordinates
            U = vec(a.ra.values, a.dec.values)
            E = vec(a.ra.values + 90, np.zeros(len(a)))
            N = np.cross(U, E)
            T = np.stack([E, N], 2)
            Q = U @ F
            jac = (
                (F[:, :2].T - (Q[:, :2] / Q[:, 2:])[:, :, None] * u[None, None, :])
                @ T
                / Q[:, 2:, None]
            )

            def cov(q):
                x, y, z = [
                    a[col + q].values.astype(float)
                    for col in ("ra_error_", "dec_error_", "ra_dec_correlation_")
                ]
                return np.stack([x * x, x * y * z, x * y * z, y * y], 1).reshape(
                    -1, 2, 2
                )

            num = (
                a.groupby("transit_id")
                .transit_id.transform("size")
                .values[:, None, None]
            )
            # Inflate individual variances to impose a floor on the precision of a transit mean.
            C = cov("random") + num * (cov("systematic") + np.eye(2) * 3**2)
            C *= np.where(a.astrometric_outcome_transit.values == 2, 9.0, 1.0)[
                :, None, None
            ]
            obs = np.vstack(
                [
                    obs,
                    rows(
                        a.t.values - mid,
                        gaia(a.t.values),
                        U,
                        F,
                        jac @ C @ jac.transpose(0, 2, 1),
                    ),
                ]
            )
    return mid, F, np.ascontiguousarray(obs), ref


def calc(obs, ref, grid):
    grid = np.ascontiguousarray(grid, dtype=float)
    out = np.zeros((len(grid), 10))
    lib.calc(len(obs), len(grid), obs, ref, grid, out)
    return out


def gridfit(obs, ref, fine=False):
    nx, ny, keep = (88, 80, 410) if fine else (48, 40, 128)
    dl = np.log(160) / nx
    dv = 200 / ny
    g = (
        np.array(
            np.meshgrid(
                np.log(0.05) + dl * (np.arange(nx) + 0.5),
                dv * (np.arange(ny) + 0.5) - 100,
            )
        )
        .reshape(2, -1)
        .T
    )
    chunks = []
    sub = np.array([[-1, -1], [-1, 1], [1, -1], [1, 1]])
    for depth in range((14 if np.ptp(obs[:, 0]) > 1 else 9) + int(fine)):
        z = calc(obs, ref, g)
        ll = -0.5 * z[:, 0] - z[:, 1]
        w = ll - z[:, 2] / (2 * 25**2)
        accept = np.zeros(len(g), bool)
        for val, n in [
            (w, keep),
            (ll, keep // 4),
            (ll - z[:, 2] / 288, keep // 4),
            (ll - 1e80 * (z[:, 3] > 0), keep // 5),
        ]:
            accept[np.argpartition(val, -n)[-n:]] = True
        if depth >= (13 if np.ptp(obs[:, 0]) > 1 else 8) + int(fine):
            accept[:] = False
        chunks.append(
            np.column_stack(
                [g[~accept], z[~accept], np.full((~accept).sum(), np.log(dl * dv))]
            )
        )
        if not accept.any():
            break
        g = (g[accept, None, :] + sub[None, :, :] * [dl / 4, dv / 4]).reshape(-1, 2)
        dl /= 2
        dv /= 2
    return np.vstack(chunks)


def quant(x, p):
    i = x.argsort()
    return np.interp([0.05, 0.5, 0.95], np.cumsum(p[i]), x[i])


def fit(id, fine=False, strict=False):
    b = bundles[id]
    mid, F, obs, ref = make(id, 220 if strict else 150, strict)
    arr = gridfit(obs, ref, fine)
    logr, vr, chi, ld, v2, E = arr[:, :6].T
    ll = -chi / 2 - ld + arr[:, -1]
    stat = dict(
        source_id=id,
        n_sm=len(b),
        n_af=len(obs) - len(b),
        arc_h=np.ptp(b.t) * 24,
        mu_mas_s=np.linalg.norm(ref[-2:]) * mas / 86400,
        approx_G=b.approx_g_mag.median(),
        t0_tdb=mid,
        chi2=chi.min(),
        dof=len(obs) * 2 - 6,
    )
    for sd in [12, 40, 25]:
        lw = ll - v2 / (2 * sd**2)
        p = np.exp(lw - logsumexp(lw))
        stat[f"Ppos{sd}"] = np.clip(p[E > 0].sum(), 0., 1.)
    stat.update(
        p_vinf20=np.clip(p[E > 400].sum(), 0., 1.),
        ess=1 / (p @ p),
        dchi_bound=chi[E <= 0].min(initial=np.inf) - chi.min(),
        dchi_unbound=chi[E > 0].min(initial=np.inf) - chi.min(),
    )
    for nm, a in [("rho", np.exp(logr)), ("vr", vr), ("E2", E)]:
        for lab, val in zip(["05", "50", "95"], quant(a, p)):
            stat[nm + lab] = val
    i = np.argmin(chi)
    state = arr[i, 6:12].reshape(2, 3) @ F.T
    for nm, val in zip(["x", "y", "z", "vx", "vy", "vz"], state.ravel()):
        stat[nm] = val
    stat["emit_tdb"] = mid - np.exp(logr[i]) / 173.14463267424
    stat["min_chi_vinf"] = np.sqrt(max(E[i], 0))
    return stat


def job(id):
    return fit(id, fine=("--fine" in sys.argv), strict=("--strict" in sys.argv))


if __name__ == "__main__":
    init()
    ids = list(bundles)
    if "--subset" in sys.argv:
        ids = ids[:20] + sorted(ids, key=lambda i: -len(bundles[i]))[:6]
    with mp.get_context("fork").Pool(int(os.getenv("WORKERS", 5))) as pool:
        ans = []
        for i, row in enumerate(pool.imap_unordered(job, ids, chunksize=5)):
            ans.append(row)
            if i % 100 == 0:
                print(i, flush=True)
        f = pd.DataFrame(ans).sort_values("source_id")
        f.to_csv(R / ("orbits" + "".join(sys.argv[1:]) + ".csv"), index=False)
        print(
            f[
                ["n_af", "chi2", "dof", "ess", "Ppos25", "dchi_bound", "rho50"]
            ].describe()
        )
        print(f.nlargest(6, "dchi_bound").iloc[:, :17].to_string(index=False))
