"""Build the small Hipparcos and observing-schedule inputs from public releases."""
import argparse
import csv
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SELECT = ROOT.parent / "selection"
HGCA_SHA256 = "23684d583baaa236775108b360c650e79770a695e16914b1201f290c1826065c"


def table(path):
    with path.open() as src:
        return list(csv.DictReader(src))


def write(path, names, rows):
    with path.open("x", newline="") as dst:
        out = csv.writer(dst, delimiter="\t", lineterminator="\n")
        out.writerow(names)
        out.writerows(rows)


def hipparcos(path, out):
    from astropy.io import fits

    if hashlib.sha256(path.read_bytes()).hexdigest() != HGCA_SHA256:
        raise ValueError("Check the HGCA version")
    hip = {int(r["hip"]) for r in table(ROOT / "inputs/hip.csv")}
    data = fits.getdata(path, 1)
    keys = (
        "hip_id gaia_source_id gaia_ra gaia_dec epoch_ra_gaia epoch_dec_gaia "
        "pmra_gaia pmdec_gaia parallax_gaia chisq"
    ).split()
    rows = [
        [int(r[k]) if k.endswith("id") else float(r[k]) for k in keys]
        for r in data
        if int(r["hip_id"]) in hip
    ]
    if len(rows) != len({r[0] for r in rows}) or len(data) != 115346:
        raise ValueError("HGCA rows")
    print(len(rows), "of", len(hip), "distinct Hipparcos IDs in HGCA")
    write(out / "hgca.tsv", keys, sorted(rows))


def epochs(path, out):
    sys.path.insert(0, str(SELECT))
    import numpy as np
    from dr4_epochs import read_votable, convert
    from gaiamock.dr4 import reduce_epoch_astrometry, GATE4_G_MAX

    metadata = {
        int(r["source_id"]): r
        for f in ("dr4", "dr4more")
        for r in table(ROOT / ("inputs/" + f + ".csv"))
    }
    raw = read_votable(path)
    if not set(raw) <= set(metadata):
        raise ValueError("Unexpected sources in epoch records")
    totals = []
    epochs_kept = []
    for sid, meta in sorted(metadata.items()):
        records = raw.get(sid, [])
        bright = float(meta["phot_g_mean_mag"]) < GATE4_G_MAX
        if not records:
            totals.append([sid, 0, 0, "", "", ""])
            continue
        result = reduce_epoch_astrometry(map(convert, records), gate4=bright)
        t = np.asarray(result["t_ast_yr"])
        if len(t) != len(set(result["transit_id"])):
            raise ValueError("Duplicate visit")
        totals.append(
            [
                sid,
                len(records),
                len(t),
                t.min() if len(t) else "",
                t.max() if len(t) else "",
                np.ptp(t) * 365.25 if len(t) else "",
            ]
        )
        keys = "transit_id t_ast_yr psi plx_factor ast_obs ast_err".split()
        for item in zip(*(result[k] for k in keys)):
            epochs_kept.append([sid, int(item[0]), *map(float, item[1:])])
    print(len(raw), "with rows of", len(metadata), "requested,", len(epochs_kept), "kept visits")
    write(out / "schedules.tsv", "source_id raw kept first_yr last_yr span_d".split(), totals)
    write(out / "transits.tsv", ["source_id", *keys], epochs_kept)
    print("Original response SHA-256", hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hgca", type=Path)
    p.add_argument("--epochs", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.hgca:
        hipparcos(args.hgca, args.out)
    if args.epochs:
        epochs(args.epochs, args.out)
