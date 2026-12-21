from fit import *

p, e, c = fit()
b, r, hh, (rr, er, co) = residual(p, detail=True)
print(
    "main",
    p,
    e,
    c,
    b,
    co,
    "rms",
    np.std(r),
    np.std(hh),
    [(k, round(float(np.std(rr[inst == j])), 2)) for j, k in enumerate(names)],
)
print("max", max(abs(rr / er)), max(abs(r)), T.min(), T.max())
cases = {
    "joint": {},
    "no Hip": dict(hip=0),
    "Gaia only": dict(hip=0, rvuse=False),
    "Hip offset": dict(freehip=True),
    "Hip frame 1 mas": dict(cal=1.0),
    "5d correlations": dict(block=True),
    "floor .15": dict(jit=0.15),
    "floor .05": dict(jit=0.05),
    "no inner RV terms": dict(extra=False),
    "no periastron 90d": dict(mask=abs(T - 2458389) > 90),
    "no periastron 180d": dict(mask=abs(T - 2458389) > 180),
}
for name, idx in zip(
    ["AAT", "HARPS", "ESPRESSO", "CORALIE"], [(0,), (1,), (2, 3), (4, 5, 6)]
):
    cases["no " + name] = dict(omit=idx)


def fixed(i, kw):
    def fun(q):
        return residual(np.insert(q, 5, i), **kw)

    sol = least_squares(
        fun,
        np.delete(p, 5),
        x_scale="jac",
        bounds=([1600, 0.2, -110, -200, 100, -180], [3100, 0.93, 70, 200, 360, 540]),
    )
    return 2 * sol.cost


with open("tests.csv", "w") as out:
    print("test,i_deg,se_deg,chi2,dchi2_63.34,dchi2_51.1,dchi2_45.8", file=out)
    for k, kw in cases.items():
        x, se, c0 = fit(p, **kw)
        row = [x[5], se[5], c0] + [fixed(i, kw) - c0 for i in [63.34, 51.1, 45.8]]
        print(k, np.round(row, 3), flush=True)
        print(k, *row, sep=",", file=out)
print("retro", fixed(120.9, {}), fixed(90, {}))
loo = np.array([fit(p, mask=np.arange(n) != i)[0][5] for i in range(n)])
print("loo", loo.min(), loo.max(), T[np.argmax(abs(loo - p[5]))])
np.savetxt(
    "transits.csv",
    np.c_[T, gy, gs, r, loo],
    delimiter=",",
    header="BJD_TDB,AL_mas,formal_se_mas,model_minus_data_mas,i_when_removed_deg",
)
np.savetxt(
    "rv.csv",
    np.c_[rt, rvv, re0, inst, rr, er],
    delimiter=",",
    header="JD,RV_mps,formal_error,group,model_minus_data,adopted_error",
)
