from search import *
from dynamics import Pgrid
import rebound, multiprocessing as mp


def one(r):
    s1 = rebound.Simulation()
    s1.units = ("day", "AU", "Msun")
    s1.add(m=0.93)
    P = r.period
    M = 30 / 332946
    ts = te.min()
    inc = np.arccos(r.ci)
    s1.add(
        m=M,
        P=P,
        e=r.e,
        inc=inc,
        omega=r.omega + pi,
        Omega=r.node,
        M=r.M + ts * 2 * pi / P,
    )
    P0 = np.exp(p[0])
    e = p[1]
    s1.add(
        m=9.3,
        P=P0,
        e=e,
        inc=p[4],
        Omega=p[5],
        omega=p[6] + pi,
        M=p[2] + ts * 2 * pi / P0,
    )
    s1.move_to_com()
    s1.integrator = "whfast"
    s1.dt = P / 28
    s1.exit_min_distance = 0.99 / 215.032
    s1.exit_max_distance = 7
    out = np.zeros(len(W))
    star = s1.particles[0]
    ax = (
        s1.particles[2].orbit(primary=s1.com(first=0, last=2)).a
        * 9.3
        / (9.3 + 0.93 + M)
    )
    K = 2 * pi * 1731.45684 * ax * np.sin(p[4]) / P0 / np.sqrt(1 - e * e)
    baseline = orbit(te, P0, e, p[2], p[4], p[5], p[6], K, ax * p[3])[0]
    try:
        for j in order:
            s1.integrate(te[j] - ts)
            out[j] = (
                p[3] * (star.x * c[j] + star.y * s[j])
                if j < N
                else star.vz * 1731.45684
            ) - baseline[j]
    except (rebound.Encounter, rebound.Escape):
        return [r.bin, r.trial, r.I, r.e, P, 0, 0, 0]
    a1 = (P / 365.25) ** (2 / 3) * M / (0.93 + M) ** (2 / 3)
    k = 2 * pi * 1731.45684 * a1 * np.sin(inc) / P / np.sqrt(1 - r.e * r.e)
    vec = np.zeros_like(out)
    vec[: len(y)] = orbit(te, P, r.e, r.M, inc, r.node, r.omega, k, a1 * p[3])[0]
    return [r.bin, r.trial, r.I, r.e, P, 1, *out, *vec]


if __name__ == "__main__":
    f, D, W, res, sig = fit()
    U, te = basis(f, D, W)
    p = f.x
    R = f.fun
    order = np.argsort(te)
    trials = []
    for P in Pgrid:
        x = pd.read_csv("trials/" + str(P) + ".csv.gz")
        trials.extend(
            [
                tuple(q)
                for q in x[(x.mass == 30) & (x.trial % 64 < 6)].itertuples(index=False)
            ]
        )
    from types import SimpleNamespace

    tasks = [SimpleNamespace(**dict(zip(x.columns, t))) for t in trials]
    with mp.get_context("fork").Pool(4) as pool:
        L = []
        for j, v in enumerate(pool.imap(one, tasks, chunksize=2)):
            if j % 100 == 0:
                print(j, flush=True)
            if v[5]:
                L.append(v)
    L = np.array(L)
    A = L[:, 6 : 6 + len(W)]
    B = L[:, 6 + len(W) :]
    rng = np.random.default_rng(909)
    noise = rng.normal(size=A.shape)
    summary = L[:, :6]
    for X in [A, B]:
        v = (U @ (noise + X * W).T.astype("f")).reshape(-1, 2, len(X))
        power = v[:, 0] ** 2 + v[:, 1] ** 2
        peak = 1 / freq[power.argmax(0)]
        summary = np.c_[
            summary,
            peak,
            power.max(0),
            (power.max(0) > 22.839024) & (abs(peak / L[:, 4] - 1) < 0.01),
        ]
    pd.DataFrame(
        summary, columns="bin trial I e period ok pn sn rn pk sk rk".split()
    ).to_csv("ncheck.csv", index=False)
