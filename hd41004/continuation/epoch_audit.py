"""Compare the local HD 41004 astrometry to published records and vary its weights."""
import argparse
import csv
from pathlib import Path
import numpy as np
import binary as b


def hipparcos(source):
    """Check the local I/239 mirror against printed volume 6, HIP 28393."""
    with source.open(encoding="latin1") as stream:
        rows = [r for r in csv.DictReader(stream, delimiter="|") if r["HIP"].strip() == "28393"]
    if len(rows) != 1:
        raise ValueError("Expected exactly one HIP 28393 entry")
    r = rows[0]
    if (r["HD"].strip(), r["CCDM"].strip(), r["m_HIP"].strip()) != ("41004", "05598-4814", "AB"):
        raise ValueError("Unexpected Hipparcos cross-identification")
    hip = (1000 * float(r["rho"]), 1000 * float(r["e_rho"]), float(r["theta"]))
    if not np.allclose(hip, [541.0, 33.0, 176.0], rtol=0.0, atol=1e-9):
        raise ValueError("Resolve discrepancy with Hipparcos printed catalogue first")
    return hip


def tokovinin(year):
    """HDS 814, IAU Commission G1 Circular 195. Angular orbit only."""
    u, v, _ = b.ellipse(b.TAU * (np.asarray(year) - 2115.230) / 175.0, 0.759, np.radians(86.8))
    e, n = 991.0 * b.sky(u, v, np.radians(10.1), np.cos(np.radians(95.0)))
    return np.hypot(e, n), np.degrees(np.arctan2(e, n)) % 360.0


def reference_table(rel):
    year = 2000 + (rel[0] - 2451545) / b.YEAR
    sep, pa = tokovinin(year)
    return [
        dict(
            row=i + 1,
            year=y,
            visual_sep_mas=s,
            visual_PA_deg=p,
            visual_minus_local_sep_mas=s - rel[1, i],
            visual_minus_local_PA_deg=(p - rel[3, i] + 180) % 360 - 180,
        )
        for i, (y, s, p) in enumerate(zip(year, sep, pa))
    ]


def scenarios(data, hip):
    # Do not change the source files. Use the same 1991 epoch and PA error.
    # Calibration alternatives below are sensitivity tests on rows 2–9.
    a, ab, rel = data
    if rel.shape != (5, 9) or not np.allclose(
        rel[0, [0, 2, 3]], [2448348.5, 2456938.2725, 2457738.945], rtol=0.0, atol=0.001
    ):
        raise ValueError("Unexpected relative astrometry snapshot")
    h = rel.copy()
    h[1:4, 0] = hip
    yield "hip_main", b.Joint((a, ab, h))
    ext = h.copy()
    rho = h[1, 1:]
    ext[2, 1:] = np.hypot(h[2, 1:], 0.0016 * rho)
    ext[4, 1:] = np.hypot(h[4, 1:], np.degrees(0.0016))
    yield "hip_scaled", b.Joint((a, ab, ext))
    floor = h.copy()
    floor[2, 1:] = np.maximum(h[2, 1:], 2.0)
    floor[4, 1:] = np.maximum(h[4, 1:], np.degrees(2.0 / rho))
    yield "hip_floor2", b.Joint((a, ab, floor))
    yield "hip_floor2_link", b.Joint((a, ab, floor), gamma_width=500.0)
    # Post-hoc deletion check only. Never prefer it based on a lower score.
    trimmed = np.delete(floor, [2, 3], axis=1)
    yield "hip_floor2_no_cte", b.Joint((a, ab, trimmed))


def starts(directory):
    # Follow one representative of each distinct local minimum, including
    # endpoints. Include fresh starting points in both directions in z.
    bank = {}
    for tag in ("fixed", "free"):
        with (directory / f"{tag}.tsv").open() as stream:
            for r in csv.DictReader(stream, delimiter="\t"):
                if r["converged"] != "True":
                    continue
                x = b.unpack(r)
                key = (tag, round(x[6]), round(x[7], 2), np.sign(x[11]), np.sign(x[2]))
                bank.setdefault(key, x)
    return list(bank.values()) + [b.initial(z, 0.4, 963.0, 0.0) for z in (-30, 30)]


def run(folder, hip_path, base, out):
    data = b.load(folder)
    hip = hipparcos(hip_path)
    out.mkdir(parents=True, exist_ok=True)
    b.write_table(out / "visual_reference.tsv", reference_table(data[2]))
    b.save_json(
        out / "catalogue.json",
        dict(
            source="Hipparcos Main Catalogue I/239, HIP 28393, HD 41004, AB",
            sep_mas=hip[0],
            sep_error_mas=hip[1],
            PA_deg=hip[2],
            local_sep_mas=data[2][1, 0],
            local_error_mas=data[2][2, 0],
            local_PA_error_kept_deg=data[2][4, 0],
            visual_reference="HDS 814, IAU Double Stars Information Circular 195 (2018), page 1",
            input_sha256=b.provenance(
                [folder / name for name in b.FILES]
                + [hip_path, base / "fixed.tsv", base / "free.tsv"]
            ),
        ),
    )
    bank = starts(base)
    rows = []
    for label, model in scenarios(data, hip):
        for name, period in [("fixed", 963.0), ("free", None)]:
            # Multiple initializations also when the observation weights change.
            fits = b.trials(model, bank, period)
            for f in fits:
                rows.append(
                    dict(
                        test=label,
                        mode=name,
                        n_rel=len(model.rel[0]),
                        radial_overlap=f["pericentre_au"] < f["A_apocentre_au"],
                        **f,
                    )
                )
            print(
                label,
                name,
                "chi2, period, K, e",
                *(round(fits[0][k], 4) for k in ["chi2", "P_A_d", "K_A_mps", "e_A"]),
                flush=True,
            )
    refine(rows, data, hip, out)


def refine(rows, data, hip, out):
    # The linked-offset model adds a nonnegative penalty. Retry its solution
    # after releasing that penalty, to catch minima missed by the first pass.
    unlinked = dict(scenarios(data, hip))["hip_floor2"]
    for mode, period in [("fixed", 963.0), ("free", None)]:
        linked = next(r for r in rows if r["test"] == "hip_floor2_link" and r["mode"] == mode)
        x = b.unpack(linked)
        for method, limit in [("trf", 1500), ("dogbox", 300)]:
            x, res = unlinked.fit(x, period, max_nfev=limit, method=method)
            polished = unlinked.summary(x, res)
            rows.append(
                dict(
                    test="hip_floor2",
                    mode=mode,
                    n_rel=9,
                    radial_overlap=polished["pericentre_au"] < polished["A_apocentre_au"],
                    **polished,
                )
            )
            if res.success:
                break
        best = min(
            r["chi2"]
            for r in rows
            if r["test"] == "hip_floor2" and r["mode"] == mode and r["converged"]
        )
        if best > linked["chi2"] + 1e-5:
            raise ValueError("Unlinked objective exceeds its constrained counterpart")
        print("hip_floor2 after cross-check", mode, best, flush=True)
    rows.sort(key=lambda r: (r["test"], r["mode"], not r["converged"], r["chi2"]))
    b.write_table(out / "catalogue_fits.tsv", rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--hip", type=Path)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(args.data, args.hip or args.data.parent / "hip1" / "hip1.csv", args.base, args.out)
