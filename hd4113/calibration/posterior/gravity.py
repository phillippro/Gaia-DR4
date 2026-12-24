"""Fit the two 2024 GRAVITY epochs together with the HD 4113 data."""
import argparse
import hashlib
import shutil
import json
import numpy as np
from model import DIR, Model, data, NAMES
from sample import run, wrap
from refine import sample, train

BASE = DIR / "gravity"
# Table 4, Roberts et al. (2026), MJD and east/north in mas with the published correlations.
SOURCE = "https://arxiv.org/html/2612.00740v1"
TABLE = np.array(
    [
        [60627.161, 463.182, 0.078, 580.074, 0.146, -0.084],
        [60632.026, 463.313, 0.064, 580.792, 0.111, -0.684],
    ]
)
DATES = TABLE[:, 0] + 2400000.5
JD = DATES[0]
XY = TABLE[:, [1, 3]]
CASES = ["nohip", "global", "local", "wide", "global_old", "raw"]


def covariance():
    se, sn, c = TABLE[:, [2, 4, 5]].T
    return np.array([[[a * a, a * b * r], [a * b * r, b * b]] for a, b, r in zip(se, sn, c)])


def arrays(case="global", floor=0.0, only=None, rv_input=None, hipfile=None):
    rows, meta, d = data(frame="raw" if case == "raw" else "local",rv_input=rv_input,hipfile=hipfile)
    iship = rows[:, 1] == 2
    if case in ("global", "wide", "global_old"):
        previous = np.array(meta["applied"])
        tie = json.loads((BASE / "frame.json").read_text())
        correction = np.array(tie["hip_minus_dr4"])
        rows[iship, 2] += rows[iship, 11:16] @ (previous - correction)
        meta["tie"] = tie
        meta["applied"] = correction.tolist()
    meta.update(
        reference_jd=float(JD),
        case=case,
        source=SOURCE,
        GRAVITY=TABLE.tolist(),
        extra_floor_mas=floor,
        only=only,
    )
    if case != "global_old":
        # Cholesky whitening acts on BOTH the data and the E,N projection rows.
        # The whitening determinant is constant for fixed covariance.
        more = []
        for i, (t, xy, cov) in enumerate(zip(DATES, XY, covariance())):
            if only is not None and only != i:
                continue
            W = np.linalg.inv(np.linalg.cholesky(cov + np.eye(2) * floor ** 2))
            for q in W:
                more.append([t, 3, q @ xy, 1.0, 1 + i, *q] + [0.0] * 9)
        rows = np.vstack([rows, more])
    return rows, meta, d


def make(case="global", floor=0.0, only=None):
    if case not in CASES:
        raise ValueError(case)
    return Model(
        arrays(case, floor, only),
        hip=case != "nohip",
        inflate=4 if case == "wide" else 1,
        state_jd=JD if case != "global_old" else 2457589.5,
    )


def initialize(mod, rng, n, index):
    ref = np.array(
        [
            526.64,
            -0.4,
            0.9005,
            -0.80,
            93,
            0.65,
            -0.13,
            31.14,
            0.674,
            10.8,
            0.88,
            -0.123,
            -0.704,
            57.6,
            1.05,
            6,
            10,
            6,
            5.5,
            1.8,
            1.0,
            2.6,
            1.8,
            21.0,
        ]
    )
    scale = np.array(
        [
            0.09,
            0.5,
            0.005,
            0.03,
            3,
            0.36,
            0.63,
            0.025,
            0.0003,
            1.0,
            0.042,
            0.034,
            0.065,
            1.6,
            0.079,
            0.8,
            2.4,
            2,
            2,
            0.64,
            0.46,
            0.5,
            0.77,
            8.0,
        ]
    )
    x = wrap(ref + rng.normal(size=(n, 24)) * scale)
    x[:, 5] = rng.uniform(-0.91, 0.94, n)
    x[: n // 5, 6] += np.pi
    x[: n // 6, 11] *= -1
    x[:, 9] += (index - 1.5) * 0.4
    x = wrap(x)
    for k in range(100):
        bad = ~np.isfinite(mod(x))
        if not bad.any():
            return x
        x[bad] = wrap(ref + rng.normal(size=(bad.sum(), 24)) * scale * 0.7)
    raise RuntimeError("Pilot initialization failed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case", choices=["global", "nohip", "local", "wide"])
    ap.add_argument("action", choices=["pilot", "train", "production"])
    ap.add_argument("index", type=int, nargs="?", default=0)
    ap.add_argument("--chunks", type=int, default=6)
    ap.add_argument("--steps", type=int, default=16000)
    args = ap.parse_args()
    folder = BASE / args.case
    folder.mkdir(parents=True, exist_ok=True)
    if args.action == "train":
        if args.case in ("global", "wide"):
            # Pilot training depends on the observations, not the retained production chains.
            # Reuse only the frozen proposal. Re-evaluate the new posterior for every draw.
            if any(folder.glob("production*.npz")):
                raise FileExistsError(folder)
            shutil.copyfile(BASE / "local" / "proposal.npz", folder / "proposal.npz")
        else:
            train(folder)
        return
    mod = make(args.case)
    manifest = dict(
        meta=mod.meta,
        names=NAMES,
        sd=mod.sd.tolist(),
        matrix_sha256=hashlib.sha256(mod.rows.tobytes()).hexdigest(),
    )
    record = folder / f"input{args.index}.json"
    if record.exists() and json.loads(record.read_text()) != manifest:
        raise ValueError("Data or configuration changed")
    if args.action == "pilot":
        record.write_text(json.dumps(manifest, indent=2) + "\n")
        run(mod, folder, args.index, chunks=args.chunks, initialize=initialize)
    else:
        if args.case in ("global", "wide"):
            record.write_text(json.dumps(manifest, indent=2) + "\n")
        if not record.exists():
            raise RuntimeError("Missing pilot manifest")
        sample(
            folder,
            mod,
            args.index,
            steps=args.steps,
            seed_offset={"global": 3300, "wide": 4400}.get(args.case, 0),
        )


if __name__ == "__main__":
    main()
