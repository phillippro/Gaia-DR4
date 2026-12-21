from joint import *
from glob import glob
import re


def get(x, circ=False):
    P, b, h, k, K, ci, O, pl, m, al, jit, R, lk, F, d = x.T
    if circ:
        x[:, 2:4] = 0
    mb, a, tide, rot, gr = phys(x)
    e = np.hypot(h, k)
    impact = a / R * abs(ci) * (1 - e**2) / (1 + k)
    return dict(
        P=P,
        lambda0=b,
        h=h,
        k=k,
        e=e,
        i=np.rad2deg(np.arccos(ci)),
        K=K,
        pl=pl,
        m=m,
        mb=mb,
        a=a,
        R=R,
        F=F,
        dil=d,
        k2=10**lk,
        spin=P / F,
        vsini=2 * pi * R * 695700 * F / P / 86400 * np.sqrt(1 - ci**2),
        tide=tide,
        rot=rot,
        gr=gr,
        classic=tide + rot,
        tot=tide + rot + gr,
        frac=gr / (tide + rot + gr),
        impact=impact,
        pulse=(impact < 1).astype(float),
        rvjit=np.exp(jit),
        ratio=(rot + tide) / gr,
    )


def logz(name):
    s = open(name + ".log").read()
    a = re.findall(r"bridge .np.float64\(([-.0-9]+)", s)
    return float(a[0]) if a else np.nan


if __name__ == "__main__":
    rows = []
    for f in sorted(glob("*.npy")):
        name = f[:-4]
        x = np.load(f)
        out = get(x, "circ" in name)
        print(
            name,
            round(logz(name), 3),
            np.round(np.percentile(out["e"], [50, 95]), 5),
            np.round(
                [np.median(out[k]) for k in ["tide", "rot", "gr", "F", "dil", "R"]], 3
            ),
            round(np.mean(out["pulse"]), 3),
        )
        for k, v in out.items():
            rows.append(
                [
                    name,
                    logz(name),
                    k,
                    *np.percentile(v, [2.5, 16, 50, 84, 95, 97.5]),
                    np.mean(v),
                ]
            )
    pd.DataFrame(
        rows, columns="run logZ_rel par p025 p16 p50 p84 p95 p975 mean".split()
    ).to_csv("stats.csv", index=False)
    x = np.vstack([np.load(f"base{n}.npy") for n in [71, 89]])
    d = get(x)
    pd.DataFrame(d).to_csv("derived.csv", index=False)
    print(pd.DataFrame(d).quantile([0.16, 0.5, 0.84]).T.round(6).to_string())
