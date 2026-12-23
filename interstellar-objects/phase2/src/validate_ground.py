"""Test the provisional one-visit associations using barycentric integrations, a withheld scan and shifted ground tracks."""

from ground_search import *
import joint
from unittest.mock import patch
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree


def propagate(res, tg):
    te = res[2]
    st = np.reshape(res[3:9], (2, 3))
    J = joint.planets(np.arange(te - 5, te + 5, 0.1))
    y = st + np.array([J(te)[0], J(te, 1)[0]])

    def rhs(t, u):
        d = J(te + t) - u[:3]
        return np.r_[u[3:], d.T @ (joint.MU / np.linalg.norm(d, axis=1) ** 3)]

    dt = tg - te
    sol = solve_ivp(
        rhs,
        (0, dt + np.sign(dt) * 0.05),
        y.ravel(),
        method="DOP853",
        rtol=2e-12,
        atol=1e-14,
        dense_output=True,
    )
    obs = fit.gaia(tg) + J(tg)[0]
    tau = dt
    for _ in range(5):
        d = sol.sol(tau)[:3] - obs
        tau = dt - np.linalg.norm(d) / 173.14463267424
    return d / np.linalg.norm(d)


def run():
    g = pack()
    rows = pd.read_csv(R / "ground_fits.csv", dtype={"tid": str, "tag": str})
    aux = pd.read_csv(O / "gaia_field.csv.gz")
    wins = pd.read_csv(O / "gaia_windows.csv")
    out = []
    controls = []
    for a in rows[(rows["mode"] == "single") & (rows.reduced < 3)].itertuples():
        sid = a.source_id
        tid = int(a.tid)
        x = (
            g[
                (g.tid == tid)
                & (g.station == a.station)
                & (g.tag == a.tag)
                & (g.night == a.night)
            ]
            .sort_values("tdb")
            .drop_duplicates("tdb")
        )
        ctx = context(sid, tid, x.tdb.values, x[["ux", "uy", "uz"]].values)
        with patch.object(joint, "make", return_value=ctx):
            res = joint.fit_joint(sid, x, [a.rho, a.vr])
        for b in sel[(sel.source_id == sid) & (sel.tid != tid)].itertuples():
            u = propagate(res, tdb(b.epoch))
            w = wins[(wins.source_id == sid) & (wins.kind == "chain")].index[
                b.visit - 1
            ]
            f = aux[aux.win == w].drop_duplicates("transit_id")
            dist, j = cKDTree(
                vec(f.ra_low_precision.values, f.dec_low_precision.values)
            ).query(u)
            pred = np.degrees(np.arctan2(u[1], u[0])) % 360, np.degrees(np.arcsin(u[2]))
            out.append(
                [
                    sid,
                    tid,
                    a.visit,
                    a.tag,
                    res[9] / res[10],
                    res[15],
                    res[16],
                    b.tid,
                    *pred,
                    np.linalg.norm(u - vec(b.ra, b.dec)) * 206264.806,
                    f.transit_id.iloc[j],
                    dist * 206264.806,
                    *res[2:9],
                ]
            )
        # Rigid rotation around a tangent axis at the centre of the ground track.
        from scipy.spatial.transform import Rotation

        u = x[["ux", "uy", "uz"]].to_numpy()
        n = u.mean(0)
        n /= np.linalg.norm(n)
        east = np.cross([0, 0, 1], n)
        east /= np.linalg.norm(east)
        for r in (120, 600, 1800):
            for j in range(16):
                th = j * np.pi / 8
                axis = east * np.cos(th) + np.cross(n, east) * np.sin(th)
                v = x.copy()
                v[["ux", "uy", "uz"]] = Rotation.from_rotvec(
                    r / 206264.806 * axis
                ).apply(u)
                controls.append([sid, tid, a.tag, r, j, test(sid, tid, v)[2]])
    df = pd.DataFrame(
        out,
        columns="sid tid visit tag nbody_reduced rms_ground_arcsec status held_tid ra dec miss_arcsec near_tid near_arcsec te x y z vx vy vz".split(),
    )
    df.to_csv(R / "heldout.csv", index=False)
    print(df.iloc[:, :13].to_string(index=False))
    c = pd.DataFrame(controls, columns="sid tid tag radius direction reduced".split())
    c.to_csv(R / "ground_controls.csv", index=False)
    print(c.assign(good=c.reduced < 3).groupby(["tag", "tid", "radius"]).good.sum())


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        fit.init()
        os.chdir(B)
        run()
