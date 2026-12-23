"""Empirical reference times from the Gaia AF/XP on-board log, near each trajectory."""

from scan import *
from snapshot import frames

w = pd.read_csv(R / "coverage.csv")
H = {n: tracks(n)[1] for n in ("1I", "2I")}
z = pd.concat([a[a.sep < 600] for a in frames()], ignore_index=True)
out = []
for i, x in w.iterrows():
    v = z[z.wid == i].drop_duplicates("transit_id")
    if not x.bracket or len(v) < 12:
        continue
    # At each source's reference epoch compute relative tangent-plane position
    # to the moving ephemeris. At zero relative position the plane predicts
    # the target's reference epoch, in seconds from the nominal FoV centre.
    t = v.dt_s.to_numpy()
    eph = H[x["name"]](x.tcb_offset + t / 86400)
    ra, dec = vec(x.ra + 90, 0), np.cross(vec(x.ra, x.dec), vec(x.ra + 90, 0))
    d = (
        (
            vec(
                v.ra_low_precision.values.astype(float),
                v.dec_low_precision.values.astype(float),
            )
            - vec(eph[:, 0], eph[:, 1])
        )
        @ np.stack((ra, dec)).T
        * 206264.806
    )
    X = np.column_stack((np.ones(len(t)), d))
    ok = np.ones(len(t), bool)
    for _ in range(5):
        beta = np.linalg.lstsq(X[ok], t[ok], rcond=None)[0]
        res = t - X @ beta
        sig = np.median(abs(res[ok] - np.median(res[ok]))) * 1.4826
        ok = np.abs(res) < max(0.012, 4 * sig)
    if ok.sum() < 10:
        continue
    at = Time(x.tcb_offset + jd0 + beta[0] / 86400, format="jd", scale="tcb").utc.isot
    out.append(
        [
            i,
            x["name"],
            x.utc,
            at,
            len(t),
            ok.sum(),
            beta[0],
            sig,
            1 / np.linalg.norm(beta[1:]),
            x.nearest_as,
            x.V_model,
        ]
    )
a = pd.DataFrame(
    out,
    columns="wid name nominal_utc fitted_ref_utc total used dt_s mad_s scan_rate_arcsec_s nearest_as model_mag".split(),
)
a.to_csv(R / "actual_scan.csv", index=False)
print(a.round(5).to_string(index=False))
