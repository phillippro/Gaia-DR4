"""Posterior predictive checks in the observed coordinates, including group covariance."""
import json
import numpy as np
from model import DIR, data, REFERENCE, MASS_RATIO
from joint import IMAGE_JD


def orbit(d, label, dates):
    def get(key):
        return d[key + "_" + label][:, None]

    outer = label == "C"
    period = get("P") * (365.25 if outer else 1.0)
    e = get("e")
    i, w, o = np.deg2rad([get("i"), get("omega"), get("node")])
    M = (dates - get("Tp")) * 2 * np.pi / period
    M = (M + np.pi) % (2 * np.pi) - np.pi
    E = np.where(M >= 0, np.pi, -np.pi)
    for _ in range(15):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    z = (np.cos(E) - e + 1j * np.sqrt(1 - e * e) * np.sin(E)) * np.exp(1j * w)
    rv = get("K") * (z.real / abs(z) + e * np.cos(w)) * (-1 if outer else 1)
    sky = (z.real + 1j * np.cos(i) * z.imag) * np.exp(1j * o) * get("a")
    return sky, rv


def compute(rows, meta, d):
    # Predict each velocity and each AL projection. d contains sampled linear parameters.
    kinds = rows[:, 1]
    rv, g, h, img = [kinds == i for i in range(4)]
    b, bv = orbit(d, "b", rows[:, 0])
    c, cv = orbit(d, "C", rows[:, 0])
    mass = d["star"][:, None] * MASS_RATIO + d["m_b"][:, None]
    b *= d["m_b"][:, None] / mass
    star = b - c * d["m_C"][:, None] / (mass + d["m_C"][:, None])
    scale = meta.get("options", {}).get("gaia_reflex", 1.)
    if scale != 1.:
        star[:, g] += (scale-1.) * b[:, g]
    sky = star * d["parallax"][:, None]
    sky[:, img] = ((c - b) * d["parallax"][:, None])[:, img]
    linear = np.stack(
        [
            d[k]
            for k in [
                "east",
                "north",
                "pmra",
                "pmdec",
                "parallax",
                "colour",
                "frame_E",
                "frame_N",
                "frame_pmE",
                "frame_pmN",
                "frame_plx",
            ]
        ],
        axis=1,
    )
    linear[:, :4] -= REFERENCE[:4]
    X = rows[:, 5:].copy()
    X[img, :] = 0
    residual = rows[:, 2] - linear @ X.T - sky.real * rows[:, 6] - sky.imag * rows[:, 5]
    checks = {}
    for j, (group, k) in enumerate(
        zip(meta["n_rv"], meta.get("rv_keys", ["C98", "C07", "MIKE", "Keck1", "Keck2", "PFS1", "PFS2"]))
    ):
        mask = rv & (rows[:, 4] == j)
        residual[:, mask] = rows[mask, 2] - bv[:, mask] - cv[:, mask] - d["offset_" + group][:, None]
        checks[group] = (
            residual[:, mask] ** 2 / (rows[mask, 3] ** 2 + d["J_" + k][:, None] ** 2)
        ).sum(axis=1)
    checks["Hipparcos"] = (residual[:, h] ** 2 / (rows[h, 3] ** 2 + d["J_Hip"][:, None] ** 2)).sum(
        axis=1
    )
    checks["SPHERE"] = ((residual[:, img] / rows[img, 3]) ** 2).sum(axis=1)
    chi = 0.0
    for j in np.unique(rows[g, 4]):
        m = g & (rows[:, 4] == j)
        r = residual[:, m]
        w = 1.0 / (rows[m, 3]**2+(np.asarray(d.get("J_CCD", np.zeros(len(r))))[:,None]*.001)**2)
        s = (d["J_Gaia"] * 0.001) ** 2
        chi += np.sum(r**2*w,axis=1)-s*np.sum(r*w,axis=1)**2/(1+s*w.sum(axis=1))
    checks["Gaia"] = chi
    return checks, residual


def main():
    from scipy.stats import chi2

    folder = DIR / "shared"
    rows, meta, _ = data()
    stats = {}
    residuals = []
    with np.load(folder / "joint_draws.npz") as z:
        # Equal number of draws per independent chain.
        all_draws = {k: z[k][::4] for k in z.files}
    for first in range(0, len(all_draws["P_b"]), 150):
        d = {k: x[first : first + 150] for k, x in all_draws.items()}
        block, r = compute(rows, meta, d)
        for k, x in block.items():
            stats.setdefault(k, []).extend(x)
        residuals.append(r)
    counts = {**meta["n_rv"], "Hipparcos": meta["n_hip"], "Gaia": meta["n_gaia"], "SPHERE": 4}
    result = {
        k: dict(
            n=counts[k],
            median_chi2=float(np.median(x)),
            posterior_predictive_tail=float(np.mean(chi2.sf(x, counts[k]))),
        )
        for k, x in stats.items()
    }
    print(json.dumps(result, indent=2))
    (folder / "predictive.json").write_text(json.dumps(result, indent=2) + "\n")
    residual = np.vstack(residuals)
    np.savetxt(
        folder / "residuals.tsv",
        np.c_[rows[:, :2], rows[:, 4], np.quantile(residual, [0.16, 0.50, 0.84], axis=0).T],
        delimiter="\t",
        header="JD\ttype\tgroup\tresid16\tresid50\tresid84",
        comments="",
    )


if __name__ == "__main__":
    main()
