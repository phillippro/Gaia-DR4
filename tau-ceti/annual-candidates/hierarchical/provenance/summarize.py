import numpy as np, pandas as pd, glob, sys
from pathlib import Path

sys.path.insert(0, "../al")
from reduce import reduce

gg = ["g" + str(j) for j in range(13)]


def collect():
    Path("small").mkdir(exist_ok=True)
    for f in sorted(Path("raw").glob("*.csv.gz")):
        out = Path("small/" + f.name.split(".")[0] + ".parquet")
        if out.exists():
            continue
        try:
            a = pd.read_csv(f)
            rows = reduce(a)
            w = pd.DataFrame(
                rows,
                columns="id transit ra dec t tb psi pf y gate nccd ngate".split() + gg,
            )
            if len(w) > 0:
                w.to_parquet(out)
        except Exception as e:
            print(f, e)


if __name__ == "__main__":
    collect()
    w = pd.read_parquet("small")
    p = pd.concat([pd.read_csv(f) for f in ["plan.csv", "ctrl.csv"]]).set_index(
        "source_id"
    )
    x = w.groupby("id")[gg].sum()
    z = p.loc[x.index].copy()
    z["alt"] = x.sum(1) - x.max(1)
    z["n2"] = np.sort(x, axis=1)[:, -2]
    z["n"] = x.sum(1)
    z["switch"] = (z.n2 >= 3) & (z.n >= 25)
    z["hip"] = z.index.isin(pd.read_csv("plan.csv").source_id)
    print(
        z.groupby(["hip", z.G.round()]).agg(
            {"switch": ["size", "sum"], "alt": "median"}
        )
    )
    print("total", len(z), z.switch.sum())
    z.to_csv("switch.csv")
