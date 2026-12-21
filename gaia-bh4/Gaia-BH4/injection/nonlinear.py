from sim import *
from scipy.optimize import least_squares
import ctypes as ct

lib = ct.CDLL("./qk.so")
fun = lib.calc
ptr = np.ctypeslib.ndpointer(dtype="float64", flags="C_CONTIGUOUS")
fun.argtypes = [ct.c_int] * 3 + [ptr] * 4 + [ct.c_double] * 2
fun.restype = None


def model(n, t, x, f):
    z = np.empty((len(t), 3))
    m = np.empty(5)
    fun(len(t), 1, n, t, x, z, m, float(f), 1.0)
    return z[:, 2] * 1000


def test(n, y, c, s, fix, seed):
    rng = np.random.default_rng(seed)
    q, p = load(n)
    ref = refq(q)
    L = 200
    plans = [plan(n, y, c, ref, rng, 1) for _ in range(20)]
    out = []
    for j, x in enumerate(q[rng.choice(len(p), L, p=p)]):
        t = plans[j % 20]
        x = x.copy()
        if fix:
            x[2:4] *= fix / np.linalg.norm(x[2:4])
        err = rng.normal(size=len(t)) * s
        u = model(n, t, x, 1) + err
        D, g = orbit(n, x[None, :], t[None, :])
        h = proj(D, g, y, c, False)[0]
        z = (h @ (h + err)) / s / np.linalg.norm(h)
        scal = (
            np.array(
                [
                    x[0] ** 2 / (y * 365.25 * 2 * pi),
                    x[0] / (2 * pi) if n == 22 else 1.0,
                    1.0,
                    1.0,
                    x[4],
                ]
            )
            * 1e-4
        )

        def fit(b, free):
            a = x.copy()
            a[:5] += scal * b[:5]
            r = model(n, t, a, b[5] if free else 0.0) - u
            return (r - r.mean()) / s

        null = least_squares(
            fit,
            np.zeros(5),
            args=(False,),
            method="lm",
            diff_step=1e-4,
            max_nfev=120,
            ftol=1e-8,
        )
        alt = least_squares(
            fit,
            np.r_[np.zeros(5), 1.0],
            args=(True,),
            method="lm",
            diff_step=1e-4,
            max_nfev=120,
            ftol=1e-8,
        )
        out.append(
            [
                n,
                y,
                c,
                s,
                fix,
                j,
                z,
                np.sign(alt.x[-1]) * sqrt(max(0, 2 * (null.cost - alt.cost))),
                alt.x[-1],
                null.success and alt.success,
            ]
        )
    df = pd.DataFrame(
        out,
        columns="n seasons cadence sigma e_override trial linear nonlinear fhat converged".split(),
    )
    print(
        n,
        y,
        c,
        s,
        fix,
        (df.linear >= 5).mean(),
        (df.nonlinear >= 5).mean(),
        df.converged.mean(),
        np.percentile(df.nonlinear - df.linear, [5, 50, 95]),
        flush=True,
    )
    df.to_csv(f"nl{seed}.csv", index=False)


tests = [
    (22, 10, 10, 5, 0),
    (22, 16, 10, 5, 0),
    (22, 12, 10, 3, 0),
    (22, 10, 20, 3, 0),
    (4, 10, 10, 100, 0),
    (4, 5, 10, 50, 0.03),
    (4, 8, 10, 30, 0.01),
    (4, 12, 10, 20, 0.003),
    (4, 3, 10, 20, 0),
]
tests += [
    (22, 6, 10, 1, 0),
    (22, 9, 10, 2, 0),
    (22, 11, 10, 3, 0),
    (22, 25, 10, 10, 0),
    (22, 12, 20, 5, 0),
    (22, 10, 40, 5, 0),
    (4, 9, 10, 100, 0),
    (4, 6, 10, 50, 0),
    (4, 13, 10, 20, 0.003),
    (4, 11, 10, 50, 0.01),
    (4, 8, 10, 100, 0.03),
    (4, 16, 10, 100, 0.01),
    (4, 14, 10, 200, 0),
    (22, 10, 15, 3, 0),
    (22, 20, 20, 10, 0),
]
j = int(sys.argv[1])
test(*tests[j], 188 + j)
