"""Cross-check archival speckle epochs and try alternative, auditable weights."""
import argparse
import csv
from pathlib import Path
import numpy as np
import erfa

import binary as b
import epoch_audit as audit
import holdouts as ho

WDS = "05598-4814"
# Table columns changed names between releases. The 2014 export has no radial error.
SOURCES = [
    ("tokovinin10.csv", "rho", "e_rho", "sigt"),
    ("Tokovinin15.csv", "Sep", None, "err"),
    ("tokovinin16b.csv", "Sep", "e_Sep", "Err"),
    ("tokovinin18.csv", "Sep", "e_Sep", "err"),
    ("tokovinin19.csv", "Sep", "e_Sep", "err"),
]


def jd_besselian(epoch):
    a, bjd = erfa.epb2jd(epoch)
    return a + bjd


def published(imaging):
    # Independently transcribed from Tokovinin et al. 2014, AJ 147, 123,
    # Table 2, arXiv 1403.4970 page 17. No asterisk (unfixed quadrant).
    records = [("Tokovinin et al. 2014 Table 2", 2013.7368, 314.3, 0.6, 342.7, 2.5)]
    for name, sep, rad, tan in SOURCES:
        with (imaging / name).open(encoding="latin1") as stream:
            for row in csv.DictReader(stream, delimiter="|"):
                if row.get("WDS", "").strip() != WDS or "".join(row["Disc"].split()) != "HDS814":
                    continue
                if "28393" not in (row.get("HIP", "") + row.get("OName", "")):
                    raise ValueError("Check WDS and HIP identifiers")
                epoch = float(row["Epoch"])
                if epoch < 100:
                    epoch += 2000
                records.append(
                    (
                        name,
                        epoch,
                        1000 * float(row[sep]),
                        float(row[rad]) if rad else None,
                        float(row["PA"]),
                        float(row[tan]),
                    )
                )
    records.sort(key=lambda r: r[1])
    if [int(r[1]) for r in records] != [2008, 2013, 2014, 2015, 2016, 2017, 2018]:
        raise ValueError("Unexpected HDS 814 record count or year")
    return records


def compare(pubs, rel):
    rows = []
    for source, epoch, rho, dr, theta, dt in pubs:
        jd = jd_besselian(epoch)
        match = np.flatnonzero(abs(rel[0] - jd) < 2)
        if len(match) > 1:
            raise ValueError("Ambiguous record in working set")
        # Adopt the quadrant continuous with the neighbouring positions for
        # this test only. Keep the original value in the output.
        flip = int(epoch) == 2013
        angle = (theta + 180 * flip) % 360
        r = dict(
            source=source,
            byear=epoch,
            jd=jd,
            sep_mas=rho,
            radial_internal_mas=dr,
            published_PA_deg=theta,
            trial_PA_deg=angle,
            tangential_internal_mas=dt,
            PA_internal_deg=np.degrees(dt / rho),
            matched_row="",
            local_minus_pub_d="",
        )
        if len(match):
            i = match[0]
            if not np.allclose([rho, angle], rel[[1, 3], i], rtol=0, atol=1e-6):
                raise ValueError("Published separation or angle disagrees with local snapshot")
            r.update(matched_row=i + 1, local_minus_pub_d=rel[0, i] - jd)
        rows.append(r)
    if [r["matched_row"] for r in rows] != [2, "", 3, "", 4, 5, 6]:
        raise ValueError("Check the compilation before adding epochs")
    return rows


def chord(rows):
    left, middle, right = rows[1:4]
    w = (middle["jd"] - left["jd"]) / (right["jd"] - left["jd"])

    def vector(r):
        return r["sep_mas"] * np.exp(1j * np.radians(r["trial_PA_deg"]))

    line = (1 - w) * vector(left) + w * vector(right)
    pos = vector(middle)
    return dict(
        fraction=w,
        interpolated_sep_mas=abs(line),
        interpolated_PA_deg=np.angle(line, deg=True),
        sep_difference_mas=abs(line) - abs(pos),
        sky_difference_mas=abs(line - pos),
        sep_only_difference_mas=(1 - w) * abs(vector(left)) + w * abs(vector(right)) - abs(pos),
        scale_adjusted_sep_difference_mas=(abs(line) - abs(pos)) / 1.0053,
    )


def read_fits(file):
    with file.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def off_sample(rows, model, base):
    fits = {
        "fixed_high": read_fits(base / "fixed.tsv")[0],
        "fixed_moderate": b.forecast_branch(base),
        "free": read_fits(base / "free.tsv")[0],
    }
    checks = []
    for row in rows:
        if row["matched_row"]:
            continue
        for label, fit in fits.items():
            rho, pa = ho.prediction(fit, row["jd"], model)
            delta = (pa[0] - row["trial_PA_deg"] + 180) % 360 - 180
            checks.append(
                dict(
                    byear=row["byear"],
                    branch=label,
                    pred_sep_mas=rho[0],
                    pred_PA_deg=pa[0],
                    delta_sep_mas=rho[0] - row["sep_mas"],
                    delta_PA_deg=delta,
                    sky_difference_mas=abs(
                        rho[0] * np.exp(1j * np.radians(delta)) - row["sep_mas"]
                    ),
                )
            )
    return checks


def augmented(data, hip, rows, recalibrate=False):
    """Eleven epochs, with all original positions and the HIP alternative."""
    a, ab, orig = data
    rel = orig.copy()
    rel[1:4, 0] = hip
    for r in rows:
        if not r["matched_row"]:
            point = [
                r["jd"],
                r["sep_mas"],
                r["radial_internal_mas"],
                r["trial_PA_deg"],
                r["PA_internal_deg"],
            ]
            rel = np.column_stack((rel, point))
        else:
            # Use the original Besselian dates where the source is identified.
            rel[0, r["matched_row"] - 1] = r["jd"]
    rel = rel[:, np.argsort(rel[0])]
    if recalibrate:
        # Only as a stress test. Do not claim that every source was on the old scale.
        before = (rel[0] >= jd_besselian(2008.0)) & (rel[0] < jd_besselian(2021.0))
        rel[1:3, before] /= 1.0053
        rel[3, before] += 0.2
    rel[2, 1:] = np.maximum(rel[2, 1:], 2.0)
    rel[4, 1:] = np.maximum(rel[4, 1:], np.degrees(2.0 / rel[1, 1:]))
    return (a, ab, rel)


class Student(b.Joint):
    """Pairwise Student t on speckle rows only, with four degrees of freedom."""

    def residual(self, params):
        res = super().residual(params)
        i = self.na + self.nb
        pairs = res[i : i + 2 * self.rel.shape[1]].reshape(2, -1)[:, 1:]
        q = np.sum(pairs ** 2, axis=0)
        weight = np.divide(6 * np.log1p(q / 4), q, out=np.full_like(q, 1.5), where=q > 0)
        pairs *= np.sqrt(weight)
        return res


def alternatives(data, hip, rows):
    trial = augmented(data, hip, rows)
    yield "normal", b.Joint(trial)
    yield "student", Student(trial)
    yield "student_link", Student(trial, gamma_width=500.0)
    yield "student_scale", Student(augmented(data, hip, rows, True))


def fit_starts(base):
    # Independent of the order of completion of the other sensitivity scans.
    return audit.starts(base)


def analyze(folder, hip_path, imaging, base, out):
    data = b.load(folder)
    hip = audit.hipparcos(hip_path)
    rows = compare(published(imaging), data[2])
    out.mkdir(parents=True, exist_ok=True)
    b.write_table(out / "speckle_sources.tsv", rows)
    b.write_table(out / "extra_predictions.tsv", off_sample(rows, b.Joint(data), base))
    b.save_json(
        out / "speckle.json",
        dict(
            chord=chord(rows),
            input_sha256=b.provenance(
                [folder / name for name in b.FILES]
                + [hip_path, base / "fixed.tsv", base / "free.tsv"]
                + [imaging / s[0] for s in SOURCES]
            ),
            published_2013="Tokovinin et al. 2014 Table 2, HDS 814. PA trial is 180 degrees from printed.",
            weights="2 mas minimum per coordinate. Student scores include a bivariate t4 term for each speckle epoch.",
        ),
    )

    seeds = fit_starts(base)
    attempts = {}
    for name, model in alternatives(data, hip, rows):
        for mode, period in [("fixed", 963.0), ("free", None)]:
            starts = seeds.copy()
            if name != "normal":
                starts.append(b.unpack(attempts["normal", mode][0]))
            if name not in ("normal", "student"):
                starts.append(b.unpack(attempts["student", mode][0]))
            if mode == "free":
                starts.append(b.unpack(attempts[name, "fixed"][0]))
            fits = b.trials(model, starts, period)
            attempts[name, mode] = fits
            print(
                name,
                mode,
                *(round(fits[0][k], 4) for k in ["chi2", "P_A_d", "K_A_mps", "e_A"]),
                "converged",
                sum(r["converged"] for r in fits),
                "/",
                len(fits),
                flush=True
            )
    # Repeat from alternative optima before comparing objectives.
    output = []
    for name, model in alternatives(data, hip, rows):
        for mode, period in [("fixed", 963.0), ("free", None)]:
            fits = attempts[name, mode]
            best = [
                b.unpack(other[0])
                for (lbl, m), other in attempts.items()
                if lbl != name and m == mode
            ]
            if mode == "free":
                best.append(b.unpack(attempts[name, "fixed"][0]))
            for x in best:
                x, res = model.fit(x, period, max_nfev=600)
                fits.append(model.summary(x, res))
            fits.sort(key=lambda r: (not r["converged"], r["chi2"]))
            print(
                "refined",
                name,
                mode,
                *(round(fits[0][k], 4) for k in ["chi2", "P_A_d", "K_A_mps", "e_A"]),
                flush=True
            )
            for f in fits:
                record = f.copy()
                record["deviance"] = record.pop("chi2")
                record["relative_deviance"] = record.pop("chi2_relative")
                output.append(
                    dict(
                        test=name,
                        mode=mode,
                        radial_overlap=f["pericentre_au"] < f["A_apocentre_au"],
                        **record
                    )
                )
    b.write_table(out / "augmented_fits.tsv", output)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--hip", type=Path)
    cli.add_argument("--imaging", type=Path)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    analyze(
        args.data,
        args.hip or args.data.parent / "hip1" / "hip1.csv",
        args.imaging or args.data.parents[2] / "imaging",
        args.base,
        args.out,
    )
