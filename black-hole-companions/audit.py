from scan import *

x = pd.read_csv("results.csv", dtype={"id": str}).set_index("id")
for i in df.index:
    f = Path("raw/" + i + "EPOCH_PARAMETERS_RVS_SINGLE.csv")
    if f.exists() and not df.loc[i].origin.startswith("Hip"):
        g = pd.read_csv(f)
        n = int(g.rv_validity_flag.sum())
        d = np.load("data/" + i + ".npz")
        if n != d["nr"] - d["ext"]:
            print("diff", i, n, int(d["nr"]), int(d["ext"]))
print(
    "sources",
    len(x),
    "joint",
    (x.nr > 0).sum(),
    (x.nr >= 3).sum(),
    "Hip",
    x[x.nh > 0][["name", "nh", "nr"]],
)
print(
    "chi>2",
    sum(x.chi > 2),
    "e >.95",
    sum(x.e50 > 0.95),
    "overlap",
    len(
        set(p.stem for p in Path("tests").glob("*"))
        | set(p.stem for p in Path("outer").glob("*"))
    ),
)
print("1", x.iloc[0][["n1", "limit", "pgauss", "pwild"]])
print(x[(x.nr == 1)][["name"]])
