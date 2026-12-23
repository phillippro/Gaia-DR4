from scan import *


def read(f):
    return pd.read_csv(R / (f + ".csv")).set_index("source_id")


z = read("orbits--fine")
q = read("orbits--strict")
z["strict_Ppos25"] = q.Ppos25
z["strict_dchi_bound"] = q.dchi_bound
z["strict_pass"] = (q.chi2 < q.dof * 3) & (q.dchi_bound > 9)
z["grid_Ppos_diff"] = abs(z.Ppos25 - read("orbits").Ppos25)
z = z.join(read("motion_by_source"))
tr = pd.read_csv(D / "transits.csv")
z = z.join(
    tr.groupby("source_id").agg(
        n_transit_std=("transit_id", "size"),
        n_ccd=("n_ccd", "sum"),
        n_G=("g_mag", "count"),
        Gmed=("g_mag", "median"),
        n_BP=("bp_mag", "count"),
        n_RP=("rp_mag", "count"),
    )
)
af = pd.read_csv(R / "star_check.csv")
ps = pd.concat([pd.read_csv(R / f) for f in ("ps1.csv", "ps1_double.csv")])
af = af.merge(ps[["transit_id", "sep", "nDetections"]], how="left", on="transit_id")
af["repeat"] = af.nearest_repeat_arcsec < 0.5
af["PSfixed"] = (af.sep < 0.5) & (af.nDetections >= 5)
af["any_fixed"] = af["repeat"] | af.PSfixed
af["first_pass"] = af.any_fixed.copy()
af["n_revisit"] = 0
rv = pd.read_csv(R / "revisit.csv").query("sep<0.5")
ids = (
    pd.read_csv(D / "linked.csv")
    .query("source_id==-4167726639")
    .sort_values("epoch")
    .transit_id.tolist()
)
for which, g in rv.groupby("which"):
    mask = af.transit_id == ids[which]
    af.loc[mask, "any_fixed"] = True
    af.loc[mask, "n_revisit"] = g.transit_id.nunique()
af.to_csv(R / "background_review.csv", index=False)
z = z.join(
    af.groupby("source_id").agg(
        n_checked=("transit_id", "size"),
        first_pass_n_fixed=("first_pass", "sum"),
        n_revisit=("n_revisit", "sum"),
        n_repeat=("repeat", "sum"),
        n_PSmulti=("PSfixed", "sum"),
        n_fixed=("any_fixed", "sum"),
    )
)
g = read("ground_test")
g = g[g.reduced < 3].reset_index().drop_duplicates("source_id").set_index("source_id")
z = z.join(g[["cat", "tag"]])
j = read("joint")
z = z.join(j[j.n_ground > 0][["n_ground", "sma_au", "ground_rms_arcsec"]])
z["flag"] = np.select(
    [z.dof <= 0, z.chi2 >= 3 * z.dof, z.dchi_bound <= 9, z.n_sm == 2],
    ["UNDERCONSTRAINED", "POOR_FIT", "BOUND_ALLOWED", "TWO_TRANSIT_ALERT"],
    default="MULTI_TRANSIT_ALERT",
)
z.loc[z.tag.notna(), "flag"] = "GROUND_BOUND_LINK"
z["check"] = np.where(
    z.n_fixed > 0,
    "STATIONARY_CONTAMINATION",
    np.where(z.n_checked > 0, "INCONCLUSIVE", "NOT_TARGETED"),
)
z.to_csv(R / "screening.csv")
short = z[z.flag.str.endswith("ALERT")].sort_values(
    ["n_sm", "dchi_bound"], ascending=False
)
short.to_csv(R / "alerts_review.csv")
print(z.flag.value_counts())
print(short.groupby(["n_sm", "check"]).size())
print(short.groupby("n_sm")[["n_checked", "n_repeat", "n_PSmulti", "n_fixed"]].sum())
print(
    "unresolved",
    short[short.n_fixed == 0][
        ["n_sm", "Ppos12", "Ppos25", "max_abs_chain"]
    ].to_string(),
)
print("median P for 2", z[z.n_sm == 2][["Ppos12", "Ppos25", "Ppos40"]].median())
print("multi repeats", short[short.n_sm == 3].n_repeat.value_counts())
print(z[z.tag.notna()][["tag", "sma_au", "ground_rms_arcsec"]])
