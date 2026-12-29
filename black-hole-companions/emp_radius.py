from scan import *

rads = pd.read_csv("radii.csv", dtype={"id": str}).set_index("id")
x = pd.read_csv("results.csv", dtype={"id": str}).set_index("id")
rows = []
for f in sorted(Path("empirical").glob("*.npz")):
    i = f.stem
    q = np.load(f)
    m = df.loc[i].m1
    rad = rads.loc[i, "radius"]
    if not np.isfinite(rad):
        continue

    def roche(P, mc):
        a = ((P / 365.25) ** 2 * (m + mc)) ** (1 / 3) * 215.032
        u = (m / mc) ** (1 / 3)
        return a * 0.49 * u * u / (0.6 * u * u + np.log1p(u))

    ok = roche(q["P"], q["mass"]) > rad
    for k in [1, 10, 30, 70, 150, 300]:
        h = ok & np.isclose(q["mass"] * 1047.35, k)
        rows.append(
            [
                i,
                df.loc[i].origin,
                rad,
                k,
                h.sum(),
                q["good"][h].sum(),
                roche(x.loc[i, "peak"], k / 1047.35),
            ]
        )
z = pd.DataFrame(rows, columns="id name Rstar mass n recovered RLpeak".split())
z.to_csv("empirical.csv", index=False)
print(z.id.nunique(), z[z.n > 0].id.nunique())
print(z.groupby("mass")[["n", "recovered"]].sum())
print(z[z.name.isin(["Hip79133", "OO1+001", "107", "108"]) & (z.mass == 30)])
