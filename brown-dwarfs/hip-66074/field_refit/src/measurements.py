"""Joint input vector, covariance, and the local Gaussian change of variables.

All Gaia positions stay on the local reference plane of their own source.
E and N offsets in a B-only image are on B's plane. For relative images,
positions are B minus A, referred to A's tangent frame. Velocities in m/s.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag, solve_triangular

P = Path(__file__).resolve().parents[1]
D = P / "data"
O = P / "results"
yr = 365.25
mas = 648000000.0 / np.pi
AU = 149597870700.0
vunit = AU / (86400 * yr)
c = 299792458.0 / vunit


def read(k):
    with (D / (k + ".csv")).open(newline="") as s:
        return list(csv.DictReader(s))


def save(f, rows):
    # Keep the previous table intact until the entire replacement has
    # been written. Each output table has one writer.
    pending = Path(f).with_name(Path(f).name + ".partial")
    with pending.open("w", newline="") as s:
        names = list(dict.fromkeys(k for v in rows for k in v))
        w = csv.DictWriter(s, fieldnames=names, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    pending.replace(f)


def tri(r):
    a, d = np.deg2rad([float(r[k]) for k in ["ra", "dec"]])
    n = np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])
    x = np.array([-np.sin(a), np.cos(a), 0.0])
    return np.array([x, np.cross(n, x), n])


def col(rows, k):
    return np.array([float(v[k]) for v in rows])


def cov(a, b, r):
    return np.array([[a * a, r * a * b], [r * a * b, b * b]])


def blocks(t, v, width=1.0):
    # Same-source clusters in a one-day observing window. AL projection
    # of a two-coordinate offset handles reversed scan directions.
    grp = np.cumsum(np.r_[True, np.diff(t) > width])
    return (grp[:, None] == grp) * (v @ v.T)


# Exploratory noise law for G 255-34 B. Each element, including the
# atom at zero, has equal prior mass. Decay times are measured in days.
PROCESS = [(0.0, 0.0)] + [
    (sig, tau) for sig in (0.5, 1.5, 3.0, 6.0, 12.0) for tau in (30.0, 180.0, 720.0)
]


# Separate diagnostic of the HIP primary transit scale and added floors.
# The B transit and common calibration uncertainties remain unchanged.
AERR = [
    (factor, sw, sv)
    for factor in (0.70, 0.85, 1.0, 1.15)
    for sw, sv in ((0.0, 0.0), (0.012, 0.009), (0.030, 0.025), (0.060, 0.040))
]


def inputs(
    s,
    sky="base",
    velocity="published",
    kpic=500.0,
    mcol=1.0,
    common_nights=False,
    omit_bjd=0.0,
    early_b=False,
    omit_host="",
    omit_field=False,
):
    """sky: base, loose, independent, large, strict, noG, noimages, refit,
    centroid, harmonics, Gonly, noPS1 or noshift. noG omits GRAVITY only."""
    assert s in ("c", "g")
    assert sky in (
        "base",
        "loose",
        "independent",
        "large",
        "strict",
        "noG",
        "noimages",
        "refit",
        "centroid",
        "harmonics",
        "Gonly",
        "noPS1",
        "noshift",
        "low",
        "mid",
        "max",
        "noNICI",
        "noHST",
        "season",
        "nocross",
        "noEuclid",
        "noCFHT",
        "hip",
        "hipraw",
        "shiftB",
        "sameframe",
        "gpB",
        "zp",
        "split",
        "earlyB",
        "detmean",
        "detmedian",
        "gpGrid",
        "Acal",
    )
    if s == "g":
        assert velocity in ("published", "raw")
    coord = [x for x in read("geometry") if x["sys"] == s]
    ref = float(coord[0]["ref_tdb"])
    rot = tri(coord[1]) @ tri(coord[0]).T
    diff = rot[2, :2] * mas / rot[2, 2]
    ga = [r for r in read("transits") if r["sys"] == s]
    assert not early_b or (s == "g" and sky == "gpGrid")
    if sky == "earlyB" or early_b:
        assert s == "g"
        ga = [r for r in ga if r["body"] == "0" or float(r["jd"]) < ref + yr]
    if sky in ("detmean", "detmedian"):
        assert s == "g"
        # Substitution on the 74 common transit IDs. Keep the A vector and
        # transit metadata fixed. These measurements reuse the Gaia photons.
        tab = {r["tid"]: r for r in read("g_detector")}
        assert len(tab) == 74 and sum(int(r["n"]) for r in tab.values()) == 537
        ga = [r for r in ga if r["body"] == "0" or r["tid"] in tab]
        assert len(ga) == 86 + len(tab)
        for r in ga:
            if r["body"] == "0":
                continue
            det = tab[r["tid"]]
            for k, l in [("y", "pipeline"), ("u", "e"), ("v", "north"), ("pf", "pf"), ("color", "cf")]:
                assert float(r[k]) == float(det[l])
            r["y"] = det[sky[3:]]
            r["scaled"] = 2.0
    if sky == "centroid":
        assert s == "c"
        tab = {
            r["tid"]: r
            for r in read("detector_transits")
            if r["sid"] == coord[1]["sid"] and r["color"] == "1.6"
        }
        ga = [r for r in ga if r["body"] == "0" or r["tid"] in tab]
        for r in ga:
            if r["body"] == "1":
                r["y"] = tab[r["tid"]]["mean"]
    obs = []
    tags = []
    ids = []
    for r in ga:
        b = int(r["body"])
        obs.append(
            [b, (float(r["jd"]) - ref) / yr, *[float(r[k]) for k in ["u", "v", "pf", "color", "y"]]]
        )
        tags.append("Gaia_" + "AB"[b])
        ids.append(r["tid"])
    num = len(obs)
    t = col(ga, "jd")
    b = col(ga, "body").astype(int)
    u, v = col(ga, "u"), col(ga, "v")
    vec = np.c_[u, v]
    common = 0.015
    # Nominal single-transit white and 1-day component floors.
    white = np.array([0.012, 2.08 if s == "c" else 0.35])
    group = np.array([0.009, 0.78 if s == "c" else 0.25])
    if sky == "centroid":
        white[1] = 2.95
    if sky in ("detmean", "detmedian"):
        white[1] = 0.0
    if sky in ("large", "loose"):
        common = 0.027
        white = np.array([0.03, 3.25 if s == "c" else 0.926])
        group = np.array([0.025, 1.5 if s == "c" else 0.75])
    C = np.diag(col(ga, "scaled") ** 2 + white[b] ** 2)
    # Common along-scan calibration shifts for contemporaneous Gaia
    # transits of A and B, and independent same-visit correlations.
    shared = common ** 2 * blocks(t, vec, 15.0 / 86400)
    pairs = np.argwhere((np.triu(shared, 1) > 0) & (b[:, None] != b))
    C += shared
    for j in [0, 1]:
        take = np.where(b == j)[0]
        C[np.ix_(take, take)] += group[j] ** 2 * blocks(t[take], vec[take])
    if sky == "independent":
        C = np.diag(C.diagonal())
    if sky == "nocross":
        C -= shared * (b[:, None] != b)
    if sky == "harmonics":
        psi = np.arctan2(u, v)
        for h in [3, 5]:
            M = np.c_[np.sin(h * psi) * b, np.cos(h * psi) * b]
            C += M @ M.T * (2.5 if s == "c" else 1.0) ** 2
    if sky == "zp":
        pf = col(ga, "pf")
        # A common parallax zero point and a possible source-dependent
        # color residual. Values are sensitivity widths, not DR4 metadata.
        C += 0.020 ** 2 * np.outer(pf, pf) + 0.10 ** 2 * np.outer(pf * b, pf * b)
    if sky in ("shiftB", "gpB"):
        g = vec * b[:, None]
        B = g @ g.T
        if sky == "shiftB":
            C += B * 5.0 ** 2
        else:
            C += B * (1.5 ** 2 if s == "g" else 2.0 ** 2) * np.exp(-abs(t[:, None] - t[None, :]) / 180.0)
    Cs = [C]
    ng = 0

    def xy(f, id, kind, dt, x, y, V, pf=(0.0, 0.0)):
        # Format 2 is B minus A. Format 3 is an absolute plate of B.
        for j, z in enumerate((x, y)):
            obs.append([kind, dt, 1.0 - j, j, pf[j], 0.0, z])
            tags.append(f)
            ids.append(str(id) + ("N" if j else "E"))
        Cs.append(V)

    if s == "c" and sky != "noimages":
        if sky != "Gonly":
            for r in read("nici"):
                if sky == "noNICI":
                    continue
                V = cov(*[float(r[k]) for k in ["eE", "eN", "rhoEN"]])
                xy(
                    "NICI",
                    r["date"],
                    2,
                    (float(r["bjd"]) - ref) / yr,
                    float(r["east"]),
                    float(r["north"]),
                    V + np.eye(2) * 5.0 ** 2,
                )
            # One estimate per HST epoch. No repetition of alternate reductions.
            for r in read("hst_dates"):
                if sky == "noHST":
                    continue
                if r["method"] == "middle" and r["sample"] in ("2015", "rapid23"):
                    xy(
                        "HST",
                        r["sample"],
                        2,
                        (float(r["bjd"]) - ref) / yr,
                        float(r["east"]),
                        float(r["north"]),
                        np.eye(2) * 100.0,
                    )
        if sky != "noG":
            a = np.load(D / "cd_astrometry.npz")
            for j, (tt, y, er, rho) in enumerate(zip(a["g_jd"], a["g_xy"], a["g_sig"], a["g_rho"])):
                if sky == "refit":
                    r = read("visit_updates")[j]
                    tt = float(r["jd"])
                    y = [float(r[q]) for q in ["east", "north"]]
                    er = [float(r[q]) for q in ["eE", "eN"]]
                    rho = float(r["rho"])
                xy("GRAVITY", j, 2, (tt - ref) / yr, *y, cov(*er, rho))
                ng += 2
    if omit_field:
        assert s == "g" and sky == "gpGrid"
    if s == "g" and sky != "noimages" and not omit_field:
        # Integrated unknown PS1 filter E,N constants and DCR coefficient.
        # The priors are broad (50 mas and 25 mas per unit tan z).
        if sky != "noPS1":
            ps = read("PS1_positions")
            pd = read("PS1_tied_dates")
            assert len(ps) == len(pd) == 25
            k = len(Cs)
            for i, (a, r) in enumerate(zip(ps, pd)):
                assert r["im"] == a["im"] and r["band"] == a["band"] and r["model"] == "normal"
                ve, vn, cr, n = [float(a[j]) for j in ["var_e", "var_n", "cov", "noise"]]
                V = 1.21 ** 2 * (np.array([[ve, cr], [cr, vn]]) + np.eye(2) * n ** 2)
                xy(
                    "PS1",
                    r["im"],
                    3,
                    float(r["t"]) / yr,
                    float(r["east"]),
                    float(r["north"]),
                    V,
                    (float(r["pf_east"]), float(r["pf_north"])),
                )
            V = block_diag(*Cs[k:])
            Cs = Cs[:k]
            for z, width in [
                (np.floor(col(ps, "mjd")), 10.0),
                (np.array([r["band"] for r in ps]), 50.0),
            ]:
                V += np.kron(np.equal.outer(z, z), np.eye(2)) * width ** 2
            dcr = np.c_[col(ps, "ze"), col(ps, "zn")].ravel()
            V += 25.0 ** 2 * np.outer(dcr, dcr)
            if sky == "season":
                season = np.floor((col(ps, "mjd") - 55197.0) / 365.25)
                V += 20.0 ** 2 * np.kron(np.equal.outer(season, season), np.eye(2))
            Cs.append(V)
        for r in read("stamp_plates"):
            if r["method"] != "core" or r["plate"] != "affine":
                continue
            tagsky = r["frame"]
            if sky == "noEuclid" and tagsky == "euclid":
                continue
            if sky == "noCFHT" and tagsky != "euclid":
                continue
            v = next(
                q
                for q in read("external_sky")
                if q["frame"] == tagsky and q["model"] == "normal" and q["part"] == "mean"
            )
            # Adopt the held-out radial scale as a conservative per-axis error.
            err = np.hypot(float(r["p68"]), 3.0 if tagsky == "euclid" else 20.0)
            xy(
                "Euclid" if tagsky == "euclid" else "CFHT",
                tagsky,
                3,
                float(v["t"]) / yr,
                float(r["east"]),
                float(r["north"]),
                np.eye(2) * err ** 2,
                (float(v["pf_east"]), float(v["pf_north"])),
            )
    hip = []
    if sky in ("hip", "hipraw"):
        assert s == "g"
        hip = read("hip")
        for r in hip:
            obs.append(
                [0, float(r["t"]), float(r["u"]), float(r["v"]), float(r["pf"]), 0.0, float(r["y"])]
            )
            tags.append("HIP2")
            ids.append(r["i"])
        M = np.c_[col(hip, "c"), col(hip, "sine")]
        F = M * col(hip, "epoch")[:, None]
        V = np.diag((1.04 * col(hip, "s")) ** 2 + 0.25 ** 2)
        if sky == "hip":
            V += 1.5 ** 2 * (M @ M.T) + 0.25 ** 2 * (F @ F.T)
        Cs.append(V)
    obs = np.array(obs, dtype=float)
    H = np.zeros((len(obs), 11))
    base = np.zeros(len(obs))
    for i, (bdy, dt, l, m, pf, cl, y) in enumerate(obs):
        d = np.array([l, m, l * dt, m * dt, cl])
        if bdy == 2:
            H[i, :5] = -d
            z2 = np.array([l, m]) @ rot[:2, :2].T
            H[i, 5:9] = np.r_[z2, z2 * dt]
            base[i] = diff @ [l, m]
        else:
            j = 0 if bdy == 0 else 5
            H[i, j : j + 5] = d
            H[i, -1] = pf
    # Gaussian forward map used only as an importance proposal. At zero
    # perturbation it equals the two-track fit on these measurement planes.
    C = block_diag(*Cs)
    assert C.shape == (len(obs), len(obs))
    W = np.linalg.solve(C[:num, :num], np.eye(num))
    normal = H[:num].T @ W @ H[:num]
    b0 = np.linalg.solve(normal, H[:num].T @ W @ obs[:num, -1])

    def matrix(V):
        chol = np.linalg.cholesky(V)
        W = solve_triangular(chol, np.eye(len(V)), lower=True)
        X = W @ H
        L = np.linalg.cholesky(np.linalg.inv(X.T @ X))
        M = L @ (L.T @ X.T) @ W
        assert np.max(abs(M @ H - np.eye(11))) < 3.0e-9
        ld = np.log(np.diag(L)).sum() - np.log(np.diag(chol)).sum()
        return np.r_[ld, M.ravel(), L.ravel(), W.ravel()]

    scales = [0.0]
    if ng:
        scales = [0.10, 0.20, 0.40, 0.80, 1.60, 3.20, 6.40, 12.8]
        if sky in ("strict", "noshift", "shiftB", "sameframe"):
            scales = [0.10]
        if sky == "loose":
            scales = [2.0, 4.0, 8.0, 16.0]
        if sky == "low":
            scales = [0.4]
        if sky == "mid":
            scales = [1.6]
        if sky == "max":
            scales = [6.4]
        if sky == "split":
            scales = [0.1, 0.5, 1.5, 4.0] * 4
    shared_scales = [5.0 if sky == "sameframe" else (0.20 if ng else 0.0)] * len(scales)
    if sky == "split" and ng:
        shared_scales = np.repeat([0.2, 2.0, 5.0, 10.0], 4).tolist()
    if sky == "gpGrid":
        assert s == "g" and ng == 0
        scales = [0.0] * len(PROCESS)
        shared_scales = [0.0] * len(PROCESS)
        pairB = (vec * b[:, None]) @ (vec * b[:, None]).T
    if sky == "Acal":
        assert s == "g" and ng == 0
        scales = [0.0] * len(AERR)
        shared_scales = [0.0] * len(AERR)
        primary = np.flatnonzero(b == 0)
        visit_a = blocks(t[primary], vec[primary])
        scale_a = col(ga, "scaled")[primary]
    variants = []
    covs = []
    for index, (scale, shared0) in enumerate(zip(scales, shared_scales)):
        V = C.copy()
        if sky == "Acal":
            factor, sw, sv = AERR[index]
            diagonal = (factor ** 2 - 1.0) * scale_a ** 2 + sw ** 2 - white[0] ** 2
            V[np.ix_(primary, primary)] += np.diag(diagonal) + (sv ** 2 - group[0] ** 2) * visit_a
        if sky == "gpGrid" and index:
            amp, tau = PROCESS[index]
            V[:num, :num] += pairB * amp ** 2 * np.exp(-abs(t[:, None] - t[None, :]) / tau)
        if ng:
            V[-ng:, -ng:] += shared0 ** 2 * np.kron(np.ones((2, 2)), np.eye(2))
        if ng:
            V[-ng:, -ng:] += np.eye(ng) * scale ** 2
        variants.append(matrix(V))
        covs.append(V)
    # RVS and SPIRou are absolute with uncertain zero points. Ground RVs
    # of Gaia-3 and CRIRES+ use free offsets. KPIC contributes one contrast.
    rv = []
    rvkeys = []
    labels = ["RVS", "SPIRou", "CRIRES"] if s == "c" else ["RVS", "HIRES", "HN", "NEID2", "NEID3"]
    if omit_bjd:
        assert s == "c" and velocity in ("published", "emp", "bt")
    excluded = 0
    if common_nights:
        assert s == "c" and velocity != "omit"
        tp = np.loadtxt(D / "published.dat")[:, 0]
        tc = np.load(D / "fit_d50_s075.npz")["time"]
        pairs0 = abs(tp[:, None] - tc) < 0.01
        assert pairs0.any(1).sum() == pairs0.any(0).sum() == pairs0.sum() == 21
    if omit_host:
        assert s == "c"
    missed_host = 0
    for r in read("velocities"):
        if r["sys"] != s:
            continue
        if omit_host and r["inst"] == "SPIRou" and r["key"] == omit_host:
            assert r["body"] == "0"
            missed_host += 1
            continue
        if r["inst"] == "CRIRES" and velocity != "published":
            continue
        if r["inst"] == "CRIRES" and common_nights and not pairs0.any(1)[int(r["key"])]:
            continue
        if r["inst"] == "CRIRES" and omit_bjd and abs(float(r["bjd"]) - omit_bjd) < 0.005:
            excluded += 1
            continue
        yr0, sig = float(r["rv"]), float(r["err"])
        if s == "g" and velocity == "raw" and r["inst"] == "HIRES":
            raw = read("rv21")[int(r["key"])]
            yr0, sig = float(raw["raw"]), float(raw["raw_err"])
        rv.append(
            [
                int(r["body"]),
                labels.index(r["inst"]),
                (float(r["bjd"]) - ref) / yr,
                yr0,
                sig,
                float(r["bis"]),
            ]
        )
        rvkeys.append((r["inst"], r["key"]))
    assert missed_host == int(bool(omit_host)), (omit_host, missed_host)
    profile = []
    if s == "c" and velocity not in ("published", "omit"):
        z = np.load(
            D / ("fit_" + dict(emp="d50_s075", bt="ext_wide", rigid="standard")[velocity] + ".npz")
        )
        q = z["Q"]
        np.testing.assert_allclose(q @ q.T, np.eye(21), atol=1.0e-8)
        assert abs(q.sum(1)).max() < 1.0e-8
        n = len(z["v"]) // 21
        values = z["v"] * 1000.0
        covar = z["C"] * 1.0e6
        if common_nights or omit_bjd:
            from scipy.linalg import helmert

            keep = np.ones(22, dtype=bool)
            if common_nights:
                assert np.allclose(tc, z["time"], rtol=0.0, atol=0.01)
                keep &= pairs0.any(0)
            if omit_bjd:
                drop = keep & (abs(z["time"] - omit_bjd) < 0.005)
                excluded = int(drop.sum())
                keep &= ~drop
            n_dates = int(keep.sum())
            assert n_dates in (20, 21)
            # Integrate out the unselected dates in the profile contrast
            # space. Padded zero rows are excluded from the likelihood.
            new = np.zeros_like(q)
            new[: n_dates - 1, keep] = helmert(n_dates, full=False)
            B = np.kron(np.eye(n), new @ q.T)
            values = B @ values
            covar = B @ covar @ B.T
            q = new
            n = -n
        profile = np.r_[n, q.ravel(), values, covar.ravel()]
        for i, t0 in enumerate(z["time"]):
            rv.append([1, 5, (t0 - ref) / yr, 0.0, 0.0, 0.0])
            rvkeys.append(("profile", str(i)))
    if omit_bjd:
        assert excluded == 1, (omit_bjd, excluded)
    if s == "c" and kpic >= 0:
        for r in read("kpic_epochs"):
            rv.append(["AB".index(r["body"]), 6, (float(r["bjd_tdb"]) - ref) / yr, 0.0, 0.0, 0.0])
            rvkeys.append(("KPIC", r["koaid"]))
    observer = np.zeros((len(obs), 3))
    observer[:num, 2] = col(ga, "los")
    if hip:
        observer[-len(hip) :, 2] = col(hip, "los")
    if s == "c":
        sun = read("earth")
        for j in range(num, len(obs)):
            tt = ref + obs[j, 1] * yr
            point = next(r for r in sun if abs(float(r["t"]) - tt) < 1.0e-6)
            observer[j] = [float(point[k]) for k in "xyz"]
    return dict(
        s=s,
        ref=ref,
        observer=observer,
        rotation=rot,
        sep=diff,
        observations=obs,
        gaian=num,
        ng=ng,
        tags=tags,
        ids=ids,
        covariance=covs,
        scales=scales,
        shared_scales=shared_scales,
        matrices=np.array(variants),
        gaia_pairs=pairs,
        b0=b0,
        rv=np.array(rv),
        rvkeys=rvkeys,
        profile=np.array(profile),
        H=H,
        base=base,
        kpic=kpic,
        sky=sky,
        velocity=velocity,
        labels=labels,
        mcol=mcol,
        common_nights=common_nights,
        omit_bjd=omit_bjd,
        early_b=(sky == "earlyB" or early_b),
        omit_host=omit_host,
    )


if __name__ == "__main__":
    for s in ["c", "g"]:
        d = inputs(s)
        print(s, "Gaia pairs", len(d["gaia_pairs"]), "N", len(d["observations"]), "rv", len(d["rv"]))
        print("Gaia-only linear coefficients", np.round(d["b0"], 6))
        print("Angular B reference", d["sep"], "mas", np.unique(d["tags"], return_counts=True))
        print("Calibration scales", d["scales"], "mas")
    for opts in [("c", "centroid", "emp"), ("c", "refit", "bt"), ("g", "noimages", "raw")]:
        inputs(*opts)
