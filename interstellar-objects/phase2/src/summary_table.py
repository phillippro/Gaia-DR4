"""Pack per-visit diagnostics with source-level evidence and human review decisions."""

from common import *

notes = {
    -4165652495: (
        "reject_link",
        "两处都在两次扫描中出现。首次光心向亮邻星漂移，成因待查。",
    ),
    -4172920543: (
        "retain_visit_1",
        "首次有稳健斜率。第二处反复出现，未能与地面短弧可靠配对。",
    ),
    -4159224401: (
        "prior_sensitive",
        "首过境仅三点。第二次仅两点且标志为 2，第三处反复出现。",
    ),
    -4174645937: ("reject_link", "第一处反复出现。第二次删点可令斜率变号。"),
    -4167693455: (
        "reject_link",
        "两处均靠近编目星，第二次仅三点，速度方向与原关联相反。",
    ),
    -4172170962: ("reject_link", "两处均靠近编目星。第一次斜率与跨过境预测反号。"),
    -4168496208: ("insufficient", "首次与编目星重合，第二次仅有星载粗定位。"),
    -4172414151: ("reject_link", "两处均有复现，场拥挤。两次斜率与原关联均不符。"),
}


def run():
    v = pd.read_csv(R / "slopes.csv")
    f = pd.read_csv(R / "field.csv")
    m = pd.read_csv(R / "models.csv")
    g = pd.read_csv(R / "ground_fits.csv", dtype={"tid": str, "tag": str})
    k = pd.read_csv(R / "known.csv").groupby("tid").sep.min()
    d = (
        pd.read_csv(R / "drift.csv")
        .query("recovery==.7")
        .pivot(index="tid", columns="drift", values="logBF_isolated_fixed")
    )
    v = v.merge(f, on=["source_id", "visit", "tid"]).merge(
        sel[["tid", "ra", "dec", "approx_g_mag", "epoch"]], on="tid"
    )
    b = m.query("floor==3 and bend==.25 and width==15").copy()
    b["min_logBF"] = b.source_id.map(m.groupby("source_id").logBF_split_link.min())
    b["review"] = b.source_id.map(lambda x: notes[x][0])
    b["note_cn"] = b.source_id.map(lambda x: notes[x][1])
    b["n_chain_tests"] = (
        b.source_id.map(g[g["mode"] == "chain"].groupby("source_id").size())
        .fillna(0)
        .astype(int)
    )
    b.to_csv(R / "sources.csv", index=False)
    z = v.merge(
        b[["source_id", "review", "model", "logBF_split_link", "min_logBF", "note_cn"]],
        on="source_id",
    )
    z["known_min_arcsec"] = z.tid.map(k)
    for sig in [1, 2]:
        z[f"logBF_isolated_fixed_drift{sig}"] = z.tid.map(d[sig])
    z["ground_trials"] = (
        z.tid.astype(str)
        .map(g[g["mode"] == "single"].groupby("tid").size())
        .fillna(0)
        .astype(int)
    )
    z["ground_best_redchi"] = z.tid.astype(str).map(
        g[g["mode"] == "single"].groupby("tid").reduced.min()
    )
    z.to_csv(R / "Gaia_ISO_8_sources.csv", index=False)


if __name__ == "__main__":
    run()
