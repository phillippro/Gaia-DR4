import numpy as np, pandas as pd, ctypes as ct, sys, emcee
from scipy.optimize import least_squares

f = ct.CDLL("./body.so").run
ptr = np.ctypeslib.ndpointer(dtype=float, flags="C_CONTIGUOUS")
f.argtypes = [ptr, ptr, ct.c_int, ptr]
f.restype = None
mode = sys.argv[1]
extra = "ex" in mode
data = pd.read_csv("frames.csv")
data = data[data.maxshift_mas < 4].copy()
data["group"] = data.file.str[:3] + data.year.astype(int).astype(str)
img = data.groupby("group").median(numeric_only=True).sort_values("year")
print(img[["year", "BA_E", "BA_N", "CA_E", "CA_N"]])
img.to_csv("epochs.csv")
sig = np.array([25, 15, 25, 12, 25, 25.0])
if "noj" in mode:
    sig[-2:] = 1.0e7
if "wide" in mode:
    sig *= 2
meas = img[["BA_E", "BA_N", "CA_E", "CA_N"]].values
base = np.array([[0.0, 0.0], [-5044.392511, 5033.148947], [-5532.839144, 5563.710306]])
mu = np.array([[-370.0, -267.0], [-333.0, -304.0], [-436.0, -194.0]])
v = np.vstack(
    [
        np.c_[np.loadtxt(k + ".txt"), np.full(len(np.loadtxt(k + ".txt")), i)]
        for i, k in enumerate("ABC")
    ]
)
t, x, y, p, z, s, n, i = v.T
i = i.astype(int)
z = (
    z
    + (base[i, 0] + (mu[i, 0] + 370) * t) * x
    + (base[i, 1] + (mu[i, 1] + 267) * t) * y
    - 145.575 * p
)
err = np.hypot(s, np.array([0.060, 0.65, 0.75])[i])
if "wide" in mode:
    err *= 1.5
D = np.array([x, y, t * x, t * y, p]).T
if "blind" in mode:
    D = np.column_stack([D] + [(i == 0) * t**j * u for j in (2, 3) for u in (x, y)])
D1 = np.linalg.pinv(D / err[:, None])
tt = np.r_[t, img.year.values - 2017.5]
order = np.argsort(abs(tt))
inv = np.argsort(order)
times = tt[order]
out = np.zeros((len(tt), 9))


def pred(q):
    if not extra:
        q = np.r_[q, 0.0, 0.0]
    f(q, times, len(tt), out)
    a = out[inv]
    pos = a[: -len(img)]
    m = pos[np.arange(len(t)), 3 * i] * x + pos[np.arange(len(t)), 3 * i + 1] * y
    w = D1 @ ((z - m) / err)
    r = z - m - D @ w
    im = a[-len(img) :, [3, 4, 6, 7]] - a[-len(img) :, [0, 1, 0, 1]]
    return r, im, w


def residual(q):
    r, im, w = pred(q)
    a = np.r_[
        r / err,
        ((im - meas) / sig[:, None]).ravel(),
        (q[0] - 0.251) / 0.015,
        (q[1] + q[2] - 0.39) / (0.06 if "loose" in mode else 0.018),
        (q[1] - 0.215) / 0.035,
    ]
    if extra:
        a = np.r_[a, q[15:] / 0.15]
    return a


def elements(q):
    m, b, c = q[:3]
    h = c / (b + c)
    R = np.array([q[3] / 145.575, q[4] / 145.575, q[11]])
    V = np.array([q[7] / 145.575, q[8] / 145.575, q[12]])
    r = np.array([(q[5] - q[3]) / 145.575, (q[6] - q[4]) / 145.575, q[13]])
    v = np.array([(q[9] - q[7]) / 145.575, (q[10] - q[8]) / 145.575, q[14]])

    def orb(x, y, M):
        g = 4 * np.pi**2 * M
        L = np.cross(x, y)
        a = 1 / (2 / np.linalg.norm(x) - y @ y / g)
        return [
            a,
            np.sqrt(max(0, 1 - L @ L / (g * a))),
            np.sqrt(abs(a) ** 3 / M),
            np.degrees(np.arccos(L[2] / np.linalg.norm(L))),
        ]

    return orb(R + h * r, V + h * v, m + b + c) + orb(r, v, b + c)


def lp(q):
    if (
        min(q[:3]) < 0.05
        or abs(q[11]) > 60
        or abs(q[12]) > 2
        or abs(q[13]) > 20
        or abs(q[14]) > 3
    ):
        return -np.inf
    r = residual(q)
    chi = r @ r
    if chi > 1300:
        return -np.inf
    a = elements(q)
    if min(a[0], a[4]) <= 0:
        return -np.inf
    return -0.5 * chi


if __name__ == "__main__":
    np.random.seed(17)
    fits = []
    for Z in [-11, 11]:
        for vz in [-0.65, 0.85]:
            q = np.array(
                [
                    0.251,
                    0.215,
                    0.175,
                    -5043,
                    5031,
                    -5538,
                    5569,
                    37,
                    -38,
                    -65,
                    75,
                    Z,
                    vz,
                    9,
                    -0.61,
                ]
                + ([0.0, 0.0] if extra else [])
            )
            sol = least_squares(residual, q, x_scale="jac", max_nfev=150, ftol=1e-9)
            q = sol.x
            r, im, w = pred(q)
            print(
                "chi",
                2 * sol.cost,
                "params",
                q.round(4),
                "orb",
                np.round(elements(q), 3),
                "rms",
                [np.std(r[i == j]) for j in range(3)],
                "AL",
                w,
                "im",
                np.round(im - meas, 1),
                flush=True,
            )
            if np.isfinite(lp(q)):
                fits.append(sol)
    if not fits:
        sys.exit()
    sol = min(fits, key=lambda a: a.cost)
    q = sol.x
    np.save(mode + "map", q)
    if len(sys.argv) < 3:
        sys.exit()
    cov = np.linalg.inv(sol.jac.T @ sol.jac)
    L = np.linalg.cholesky(cov)

    def prob(x):
        return lp(q + L @ x)

    walkers = 48
    sam = emcee.EnsembleSampler(walkers, len(q), prob)
    sam.run_mcmc(np.random.randn(walkers, len(q)) * 0.25, int(sys.argv[2]))
    chain = sam.get_chain()
    np.save(mode, chain[::5] @ L.T + q)
    print("accept", sam.acceptance_fraction.mean(), sam.get_autocorr_time(tol=0))
