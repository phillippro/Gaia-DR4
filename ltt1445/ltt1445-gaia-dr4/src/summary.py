from fit import *
import glob


def draws(n):
    a = np.load(n + ".npy")[200:]
    return a.reshape(-1, a.shape[-1])


def force(q):
    v = q.T
    out = 0
    for m, ra, de, Z in [(v[1], v[3], v[4], v[11]), (v[2], v[5], v[6], v[11] + v[13])]:
        out += (
            4
            * np.pi**2
            * m
            * np.array([ra, de])
            / ((ra**2 + de**2) / 145.575**2 + Z**2) ** 1.5
        )
    return out.T


def summ(n):
    q = draws(n)
    g = force(q)
    a = np.array([elements(x) for x in q[::5]])
    d = dict(
        zip(
            "M_A M_B M_C M_BC aE aN acc PA".split(),
            [
                *q.T[:3],
                q[:, 1] + q[:, 2],
                *g.T,
                np.linalg.norm(g, axis=1),
                np.degrees(np.arctan2(*g.T)) % 360,
            ],
        )
    )
    d.update(dict(zip("aout eout Pout iout ain ein Pin iin".split(), a.T)))
    if "ex" in n:
        d.update(dE=q[:, 15], dN=q[:, 16], exmag=np.linalg.norm(q[:, 15:], axis=1))
    return [
        [n, k, *np.percentile(v, [2.5, 16, 50, 84, 95, 97.5])] for k, v in d.items()
    ]


if __name__ == "__main__":
    df = pd.DataFrame(
        sum(
            [
                summ(n)
                for n in "mainP mainN exP exN wideP nojP blindP blindN exlooseP".split()
            ],
            [],
        ),
        columns="mode key low q16 median q84 q95 high".split(),
    )
    df.to_csv("posterior.csv", index=False)
    print(df.pivot(index="key", columns="mode", values="median").round(3).to_string())
    print(
        df[(df["key"].isin(["acc", "exmag", "dE", "dN"]))]
        .round(4)
        .to_string(index=False)
    )
