"""Independent Hipparcos-2 to Gaia DR4 tie. No stars inside the target's 22 deg field enter training."""
import hashlib
import json
import subprocess
from pathlib import Path
from urllib.parse import urlencode
import numpy as np

BASE = Path(__file__).resolve().parents[1] / "work" / "posterior" / "gravity"
SQL = """SELECT TOP 125000 h.hip,h.ra AS hra,h.dec AS hdec,h.pm_ra AS he,h.pm_de AS hn,h.plx AS hp,h.e_ra_rad AS err_e,h.e_de_rad AS err_n,h.e_pm_ra AS err_pe,h.e_pm_de AS err_pn,h.e_plx AS err_p,g.source_id,g.ra,g.dec,g.pmra,g.pmdec,g.ra_error,g.dec_error,g.parallax_error,g.pmra_error,g.pmdec_error,g.parallax,g.ref_epoch,g.ruwe,g.phot_g_mean_mag AS mag,g.bp_rp,g.radial_velocity FROM public.hipparcos_newreduction AS h JOIN gaiadr3.hipparcos2_best_neighbour AS x ON h.hip=x.original_ext_source_id JOIN gaiadr4.gaia_source AS g ON x.source_id=g.source_id WHERE h.sn=5 AND h.nc=1 AND h.f2<2 AND h.hip<>3391 AND g.ruwe<1.2 AND g.phot_g_mean_mag BETWEEN 6 AND 9.5"""
URL = "https://gea.esac.esa.int/tap-server/tap/sync?" + urlencode(
    dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=150000, QUERY=SQL)
)
# Reference direction, G and BP-RP used only to evaluate the calibration.
TARGET = (10.8027863491, -37.9831881748, 7.7399054, 0.8509908)
MAS = 180 / np.pi * 3600000


def sky(ra, dec):
    a, b = np.radians(ra), np.radians(dec)
    e = np.column_stack([-np.sin(a), np.cos(a), np.zeros_like(a)])
    r = np.column_stack([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)])
    return r, e, np.cross(r, e)


def dot(a, b):
    return np.sum(a * b, axis=1)


def offsets(d):
    # Independent spatial propagation in the local Cartesian basis of Gaia.
    r, e, n = sky(d["ra"], d["dec"])
    h, he, hn = sky(d["hra"], d["hdec"])
    delta = (1991.25 - d["ref_epoch"])[:, None]
    mu = (e * d["pmra"][:, None] + n * d["pmdec"][:, None]) / MAS
    k = np.nan_to_num(d["radial_velocity"]) * d["parallax"] / MAS * 31557600 / 149597870.7
    v = mu + k[:, None] * r
    g = r + v * delta
    hv = he * d["he"][:, None] + hn * d["hn"][:, None]
    a, b = dot(g, r), dot(h, r)

    def proj(u):
        pos = (dot(h, u) / b - dot(g, u) / a) * MAS
        pm = (dot(hv, u) * b - dot(h, u) * dot(hv, r)) / b ** 2 - MAS * (
            dot(v, u) * a - dot(g, u) * dot(v, r)
        ) / a ** 2
        return pos, pm

    x, xe = proj(e)
    y, yn = proj(n)
    return np.column_stack([x, y, xe, yn, d["hp"] - d["parallax"] / np.linalg.norm(g, axis=1)])


def basis(ra, dec, mag, color):
    r, e, n = sky(ra, dec)
    A = np.stack([n, -e], axis=1)  # displacement = rotation vector cross stellar direction
    B = np.stack([e, n], axis=1)  # dipolar glide
    gm = np.atleast_1d(mag) - TARGET[2]
    c = np.atleast_1d(color) - TARGET[3]
    v = np.concatenate([A, B, A * gm[:, None, None], A * c[:, None, None]], axis=2)
    plx = np.column_stack([np.ones(len(r)), r, gm, c])
    return v, plx[:, None, :]


def solve(X, y, s):
    # Student-t score (4 degrees of freedom), with diagonal measurement weights.
    q = X.reshape(-1, X.shape[-1])
    u = y.ravel()
    s = s.ravel()
    w = 1 / (s * s)
    old = np.zeros(q.shape[1])
    for _ in range(30):
        beta = np.linalg.solve(q.T @ (w[:, None] * q), q.T @ (w * u))
        if np.max(abs(beta - old)) < 1e-8:
            break
        w = 5 / (4 * s * s + (u - q @ beta) ** 2)
        old = beta
    return beta


def read_catalog(path):
    # Gaia source identifiers need all 64 bits even if the physical columns are floats.
    with path.open() as stream:
        fields = stream.readline().strip().split(",")
    dtype = [(name, "i8" if name in ("source_id", "hip") else "f8") for name in fields]
    return np.genfromtxt(path, delimiter=",", skip_header=1, dtype=dtype, encoding="utf8")


def select(path):
    d = read_catalog(path)
    if "hip" not in d.dtype.names or 3391 in d["hip"] or not 20000 < len(d) < 125000:
        raise ValueError("Check target exclusion, server response and MAXREC")
    if np.unique(d["hip"]).size != len(d):
        raise ValueError("Non-unique Hipparcos matches")
    _, group, counts = np.unique(d["source_id"], return_inverse=True, return_counts=True)
    x = offsets(d)
    t = d["ref_epoch"] - 1991.25
    s = np.sqrt(
        np.column_stack(
            [
                d["err_e"] ** 2 + d["ra_error"] ** 2 + (t * d["pmra_error"]) ** 2,
                d["err_n"] ** 2 + d["dec_error"] ** 2 + (t * d["pmdec_error"]) ** 2,
                d["err_pe"] ** 2 + d["pmra_error"] ** 2,
                d["err_pn"] ** 2 + d["pmdec_error"] ** 2,
                d["err_p"] ** 2 + d["parallax_error"] ** 2,
            ]
        )
    )
    keep = (
        (counts[group] == 1)
        & (np.hypot(x[:, 0], x[:, 1]) < 50)
        & (np.hypot(x[:, 2], x[:, 3]) < 8)
        & (abs(x[:, 4]) < 6)
        & (d["err_e"] < 2)
        & (d["err_n"] < 2)
        & np.isfinite(d["bp_rp"])
        & np.all(np.isfinite(x) & np.isfinite(s) & (s > 0), axis=1)
    )
    return len(d), d[keep], x[keep], s[keep]


def fit(path):
    total, d, x, s = select(path)
    # Select the held-out field in the original Hipparcos coordinates, as in the local query.
    separation = sky(d["hra"], d["hdec"])[0] @ sky(10.8028, -37.9832)[0][0]
    test = separation >= np.cos(np.deg2rad(22))
    train = ~test
    if test.sum() < 500:
        raise ValueError("Truncated sky coverage")
    v, z = basis(d["ra"], d["dec"], d["mag"], d["bp_rp"])
    tv, tz = basis(*TARGET)

    def regress(mask):
        betas = [
            solve(q[mask], x[mask, sl], s[mask, sl])
            for q, sl in [(v, slice(0, 2)), (v, slice(2, 4)), (z, slice(4, 5))]
        ]

        def evaluate(v, z):
            return np.column_stack([v @ betas[0], v @ betas[1], z @ betas[2]])

        return evaluate, betas

    pred, beta = regress(train)
    point = pred(tv, tz)[0]
    residual = x - pred(v, z)
    # Equal-area sky cells outside the target field for spatial cross-validation.
    j = np.minimum(11, ((1 + np.sin(np.deg2rad(d["dec"]))) * 6).astype(int))
    i = np.floor(d["ra"] / 15).astype(int)
    cell = i + 24 * j
    fold = (i + 2 * j) % 4
    patches = []
    for k in range(4):
        evaluate, _ = regress(train & (fold != k))
        check = train & (fold == k)
        differences = x[check] - evaluate(v[check], z[check])
        ids = cell[check]
        for group in np.unique(ids):
            mask = ids == group
            if mask.sum() >= 40:
                patches.append(np.median(differences[mask], axis=0))
    if len(patches) < 240:
        raise ValueError("Insufficient sky coverage")
    scatter = np.sqrt(np.mean(np.asarray(patches) ** 2, axis=0))
    sigma = np.maximum(scatter, [0.25, 0.25, 0.10, 0.10, 0.10])
    return dict(
        input_rows=total,
        n=int(train.sum()),
        held_out_n=int(test.sum()),
        hip_minus_dr4=point.tolist(),
        sigma=sigma.tolist(),
        sky_cells=len(patches),
        sky_cv_rms=scatter.tolist(),
        held_out_median=np.median(x[test], axis=0).tolist(),
        held_out_residual=np.median(residual[test], axis=0).tolist(),
        held_out_scatter=(
            1.4826 * np.median(abs(residual[test] - np.median(residual[test], axis=0)), axis=0)
        ).tolist(),
        position_beta=beta[0].tolist(),
        motion_beta=beta[1].tolist(),
        parallax_beta=beta[2].tolist(),
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
    )


def main(*, offline=False):
    BASE.mkdir(parents=True, exist_ok=True)
    path = BASE / "controls_allsky.csv"
    if not path.exists():
        if offline:
            raise FileNotFoundError(path)
        tmp = path.with_suffix(".part")
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--compressed",
                "--retry",
                "2",
                "--max-time",
                "1200",
                URL,
                "-o",
                str(tmp),
            ],
            check=True,
        )
        out = fit(tmp)
        tmp.replace(path)
    else:
        out = fit(path)
    text = json.dumps(out, indent=2, allow_nan=False) + "\n"
    print(text)
    (BASE / "frame.json").write_text(text)


if __name__ == "__main__":
    main()
