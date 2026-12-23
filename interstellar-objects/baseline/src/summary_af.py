from scan import *
from snapshot import frames


def summarize():
    w = pd.read_csv(R / "windows.csv")
    q = []
    near = []
    for df in frames():
        for j, a in df.groupby("wid"):
            q.append(
                [
                    j,
                    len(a),
                    a.sep.min(),
                    a.ac_arcsec.min(),
                    a.ac_arcsec.max(),
                    (a.sep < 5).sum(),
                    (a.sep < 1).sum(),
                    ((a.sep > 30) & (a.sep < 120)).sum(),
                    a.dt_s[a.sep.idxmin()],
                ]
            )
            near.append(a.nsmallest(6, "sep"))
    a = (
        pd.DataFrame(
            q,
            columns="wid n nearest_as ac_min ac_max within5 within1 annulus dt_nearest".split(),
        )
        .sort_values("nearest_as")
        .groupby("wid")
        .agg(
            dict(
                n="sum",
                nearest_as="min",
                ac_min="min",
                ac_max="max",
                within5="sum",
                within1="sum",
                annulus="sum",
                dt_nearest="first",
            )
        )
    )
    print("missing", set(range(len(w))) - set(a.index))
    w = w.join(a)
    w["bracket"] = (w.ac_min < 0) & (w.ac_max > 0)
    # Check stars within 3 arcmin of predicted position, a local coverage diagnostic.
    w["local"] = w.annulus > 0
    w.to_csv(R / "coverage.csv", index=False)
    b = pd.concat(near).sort_values("sep")
    b.to_csv(R / "nearest_af.csv", index=False)
    print(
        w[
            [
                "name",
                "utc",
                "ac_deg",
                "n",
                "nearest_as",
                "bracket",
                "annulus",
                "dt_nearest",
            ]
        ]
        .round(3)
        .to_string()
    )
    print(w.groupby("name")[["n", "bracket", "local", "within1", "within5"]].sum())
    print(b.head(6).to_string())


if __name__ == "__main__":
    summarize()
