from scan import *
from scipy.stats import chi2

a = (
    pd.read_parquet(D / "ccd.parquet")
    .query("astrometric_outcome_ccd==1")
    .sort_values("epoch")
)
b = pd.read_csv(D / "linked.csv")
v = vec(b.ra.values, b.dec.values)
b[["x", "y", "z"]] = v
g = b.groupby("source_id")
h, l = g.first(), g.last()
rates = (l[["x", "y", "z"]] - h[["x", "y", "z"]]).div(
    (l.epoch - h.epoch) * 86400, axis=0
) * 206264806.247
out = []
for tr, q in a.groupby("transit_id"):
    if len(q) < 2:
        continue
    z = q.iloc[0]
    s = int(q.source_id.iloc[0])
    e = vec(z.ra + 90, 0)
    p = vec(z.ra, z.dec)
    north = np.cross(p, e)
    ha = np.radians(q.position_angle_scan.mean())
    al = e * np.sin(ha) + north * np.cos(ha)
    u = vec(q.ra.values, q.dec.values)
    d = (u - p) @ al * 206264806.247
    w = np.linalg.eigvalsh(
        np.stack(
            [
                q.ra_error_random**2,
                q.ra_error_random * q.dec_error_random * q.ra_dec_correlation_random,
                q.ra_error_random * q.dec_error_random * q.ra_dec_correlation_random,
                q.dec_error_random**2,
            ],
            1,
        ).reshape(-1, 2, 2)
    )[:, 0]
    wt = 1 / (w + 3**2)
    t = (q.epoch.values - z.epoch) * 86400
    t -= np.average(t, weights=wt)
    den = np.sum(wt * t * t)
    if den <= 0:
        continue
    dv = (d * wt * t).sum() / den
    err = den**-0.5
    pred = rates.loc[s].values @ al
    out.append(
        [
            s,
            tr,
            len(q),
            z.astrometric_outcome_transit,
            np.ptp(t),
            dv,
            err,
            pred,
            dv / err,
            (dv - pred) / err,
        ]
    )
o = pd.DataFrame(
    out,
    columns="source_id transit_id nCCD transit_flag span_s observed_al err_al chain_al z_static z_chain".split(),
)
o.to_csv(R / "motion.csv", index=False)
o = o[(o.nCCD >= 3) & (o.span_s >= 9) & (o.transit_flag == 1)]
m = o.groupby("source_id").agg(
    n_slope=("z_static", "size"),
    max_abs_static=("z_static", lambda z: z.abs().max()),
    max_abs_chain=("z_chain", lambda z: z.abs().max()),
)
m.to_csv(R / "motion_by_source.csv")
z = pd.read_csv(R / "orbits--fine.csv").set_index("source_id").join(m)
for n in [
    z,
    z.query("n_sm>=4"),
    z.query("n_sm>=3 and chi2<3*dof and dchi_bound>9"),
    z.query("n_sm==2 and chi2<3*dof and dchi_bound>9"),
]:
    print(
        len(n),
        n.n_slope.count(),
        (n.max_abs_static > 3).sum(),
        (n.max_abs_chain > 3).sum(),
    )
print(
    z.query("n_sm>=3 and chi2<3*dof and dchi_bound>9")[
        ["n_slope", "max_abs_static", "max_abs_chain"]
    ]
)
