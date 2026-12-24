"""Sensitivity fits using the HGCA motion difference in place of Hipparcos rows."""
import argparse
from pathlib import Path
import numpy as np

import binary as b
import hgca
import hip_joint as hj
import speckle as sp

SCENARIOS = [
    ("A_A", 0.0, 0.0),
    ("blend_A", hgca.BETA_H, 0.0),
    ("A_blend", 0.0, hgca.BETA_G),
    ("blend_blend", hgca.BETA_H, hgca.BETA_G),
]


class JointMotion(hj.JointScans):
    def __init__(self, augmented, e, h, g, bh, bg):
        # Disable the 1991 catalogue row, and supply no Hipparcos residuals.
        super().__init__(augmented, None, 0.0, 0.0, 1.0, 500.0)
        self.d, cov, _ = hgca.measure(e)
        self.W = np.linalg.inv(np.linalg.cholesky(cov))
        ht, gt = hgca.epoch(e, "hip"), hgca.epoch(e, "gaia")
        hp, gp = hgca.projection(*h, ht), hgca.projection(*g, gt)
        dt = (gt - ht)[:, None]
        self.scans = tuple(np.r_[a, bgdata] for a, bgdata in zip(h, g))
        self.mix = np.column_stack((hp[:2] / dt, gp[3:] - gp[:2] / dt))
        light = np.r_[np.full(len(h[0]), bh), np.full(len(g[0]), bg)]
        self.components = np.column_stack((light - self.mb / self.total, 1 - light))

    def anomaly(self, x):
        along = hgca.responses(x, self.scans)
        return self.mix @ (along * self.components)

    def residual(self, x):
        ref = super().residual(x)
        v = self.anomaly(x).sum(axis=1)
        return np.r_[ref, self.W @ (v - self.d)]

    def summary(self, x, result):
        r = super().summary(x, result)
        r.pop("scan_chi2")
        r.pop("scan_delta_vs_null")
        wide, inner = self.anomaly(x).T
        r.update(
            hgca_chi2=result.fun[-2:] @ result.fun[-2:],
            pred_east=wide[0] + inner[0],
            pred_north=wide[1] + inner[1],
            outer_east=wide[0],
            outer_north=wide[1],
        )
        return r


def models(folder, catalogue, imaging):
    data = b.load(folder)
    rows = sp.compare(sp.published(imaging), data[2])
    e, _ = hgca.matching(catalogue, folder / hgca.HG)
    h, g, _ = hgca.designs(folder, e)
    aug = sp.augmented(data, (541.0, 33.0, 176.0), rows)
    for tag, bh, bg in SCENARIOS:
        yield tag, JointMotion(aug, e, h, g, bh, bg)


def seeds(out, base):
    values = hgca.bank(base, out)
    fixed = [
        b.unpack(r)
        for r in sp.read_fits(out / "hip_joint.tsv")
        if r["mode"] == "fixed" and r["test"] == "primary" and r["converged"] == "True"
    ]
    free = [
        b.unpack(values[n])
        for n in [
            "scan_primary_free",
            "scan_primary_moderate",
            "scan_primary_long",
            "student_link_free",
        ]
    ]
    extra = sp.read_fits(out / "hip_extra_starts.tsv")
    for target in (798, 861, 1190):
        row = min(
            (r for r in extra if r["converged"] == "True"),
            key=lambda r: abs(float(r["P_A_d"]) - target),
        )
        free.append(b.unpack(row))
    return fixed, free


def run(folder, catalogue, imaging, out, base):
    fixed, free = seeds(out, base)
    fits = []
    leading = {}
    for name, model in models(folder, catalogue, imaging):
        for mode, p in [("fixed", 963.0), ("free", None)]:
            starts = fixed.copy() if p else free + [b.unpack(r) for r in leading[name, "fixed"][:2]]
            if name != "A_A":
                starts.append(b.unpack(leading["A_A", mode][0]))
            rows = b.trials(model, starts, p)
            # A separate trust-region retry for any lower-scoring unfinished trial.
            candidate = min(rows, key=lambda r: r["chi2"])
            if candidate["chi2"] < rows[0]["chi2"] - 1.0e-5:
                x, res = model.fit(b.unpack(candidate), p, max_nfev=1000)
                rows.append(model.summary(x, res))
            rows.sort(key=lambda r: (not r["converged"], r["chi2"]))
            leading[name, mode] = rows
            for r in rows:
                r["deviance"] = r.pop("chi2")
                r["relative_deviance"] = r.pop("chi2_relative")
                fits.append(
                    dict(
                        test=name,
                        mode=mode,
                        radial_overlap=r["pericentre_au"] < r["A_apocentre_au"],
                        **r
                    )
                )
            print(
                name,
                mode,
                *(
                    round(rows[0][k], 5)
                    for k in (
                        "deviance",
                        "hgca_chi2",
                        "P_A_d",
                        "K_A_mps",
                        "e_A",
                        "A_axis_mas",
                        "cos_i_A",
                        "pericentre_au",
                    )
                ),
                sum(r["converged"] for r in rows),
                len(rows),
                flush=True
            )
    b.write_table(out / "hgca_fits.tsv", fits)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--hgca", type=Path)
    cli.add_argument("--imaging", type=Path)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(
        args.data,
        args.hgca or args.data.parents[1] / hgca.NAME,
        args.imaging or args.data.parents[2] / "imaging",
        args.out,
        args.base,
    )
