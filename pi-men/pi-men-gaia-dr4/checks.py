from fit import *
from scipy.optimize import minimize_scalar, brentq

p = fit()[0]


def mass(p, m=1.087):
    P, e, w, tp, K, i, N = p
    a = K * P * sqrt(1 - e**2) / (2 * pi * 1731456.84 * sin(i * D))
    return (
        brentq(lambda z: z**3 / (m + z) ** 2 - a**3 / (P / 365.25) ** 2, 0, 1) * 1047.35
    )


print("mass", mass(p), [mass(p, m) for m in [1.0, 1.05, 1.1, 1.15, 1.2]])
for inc in [45, 120, 150]:
    for node in [90, 270]:
        pp, _, cost = fit(np.r_[p[:5], inc, node])
        print("start", inc, node, pp[5:], cost)


def report(p, **kw):
    result = least_squares(lambda a: residual(a, **kw), p, x_scale="jac")
    cov = np.linalg.inv(result.jac.T @ result.jac)
    dp = np.eye(7) * 1e-5
    grad = np.array([(mass(p + d) - mass(p - d)) / 2e-5 for d in dp])
    print(
        "parameters",
        result.x,
        "formal sigma",
        np.sqrt(np.diag(cov)),
        mass(result.x),
        np.sqrt(grad @ cov @ grad),
    )


report(p)
with open("blocks.csv", "w") as f:
    print("start_JD,end_JD,n_removed,i,se", file=f)
    for t in np.arange(T.min(), T.max(), 182.625):
        mask = (T < t) | (T >= t + 182.625)
        if mask.all():
            continue
        x, se, c = fit(p, mask=mask)
        print(t, t + 182.625, n - mask.sum(), x[5], se[5], sep=",", file=f)
j = 0.075
for it in range(10):
    p1, _, _ = fit(p, jit=j)
    b, r, hres, (rr, er, co) = residual(p1, jit=j, detail=True)

    def optimize(res, err):
        def nll(s):
            var = err**2 + s**2
            return sum(np.log(var) + res**2 / var)

        return minimize_scalar(nll, method="bounded", bounds=(0, 30)).x

    j = optimize(r, gs)
    floor = np.array([optimize(rr[inst == k], re0[inst == k]) for k in range(7)])
    rerr[:] = np.hypot(re0, floor[inst])
print("jitter", j, floor)
report(p1, jit=j)
for hip in [0, 1]:

    def ast(q):
        return residual(np.r_[p0[:5], q], hip=hip, rvuse=False)

    sol = least_squares(ast, p[5:])
    print(
        "fixed Damasso orbit hip",
        hip,
        sol.x,
        2 * sol.cost,
        np.sqrt(np.diag(np.linalg.inv(sol.jac.T @ sol.jac))),
    )
