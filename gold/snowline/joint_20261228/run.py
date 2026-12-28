"""Recompute population fits and survey power using the public numerical inputs.

Examples from this directory
    python3 -B run.py
    python3 -B run.py --all --out /new/directory
    python3 -B run.py --only power
"""
from pathlib import Path
import argparse
import os
import sys
import tempfile
from types import SimpleNamespace

for name in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
             "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "code"))

import numpy as np
import disks
from inference import MAIN
from likelihood import Joint, Likelihood
from shared import D, R, axis, by, load, read, rng, save


class Grid(SimpleNamespace):
    def __len__(self):
        return len(self.w)


def require(value, label):
    if not value:
        raise ValueError(label)


def grid(name, role):
    parts = sorted(D.glob(f"{name.lower()}_{role}_*.npz"))
    require(parts, f"Missing {name} {role} quadrature.")
    blocks = []
    offsets = []
    for path in parts:
        arrays = {k: v.astype(float) for k, v in load(path).items()}
        keys = {"p", "m", "q", "w"}
        if name == "RV":
            keys.add("z")
        if role == "events":
            keys.add("background")
        require(set(arrays) in (keys, keys | {"a"}), f"Unexpected fields in {path.name}")
        shape = arrays["p"].shape
        if role == "events":
            require(len(shape) == 2 and shape[1] == 256, path)
            dark_offset = arrays.pop("background")
            require(dark_offset.shape == (shape[0],) and np.isfinite(dark_offset).all()
                    and (dark_offset >= 0).all(), path)
            offsets.append(dark_offset)
        else:
            require(len(shape) == 1, path)
        require(all(a.shape == shape and np.isfinite(a).all() for a in arrays.values()), path)
        if "a" not in arrays:
            arrays["a"] = axis(arrays["p"], arrays["m"], arrays["q"])
        arrays.setdefault("z", np.zeros(shape))
        require(all((arrays[k] > 0).all() for k in ("m","q","p","a")), path)
        require((arrays["w"] >= 0).all(), path)
        blocks.append(arrays)
    result = Grid(**{k: np.concatenate([v[k].ravel() for v in blocks]) for k in blocks[0]})
    return result, np.concatenate(offsets) if offsets else None


def terms():
    reference = by(read(R/"fit_inputs.csv"), "survey")
    output = []
    for name in ("Gaia", "RV"):
        row = reference[name]
        event, bg = grid(name, "events")
        selection, _ = grid(name, "selection")
        require(len(bg) == int(row["events"]) and len(event) == int(row["proposals"]), name)
        require(len(selection) == int(row["exposure_nodes"]), name)
        np.testing.assert_allclose(selection.w.sum(), float(row["effective_area"]), rtol=1e-11)
        record = SimpleNamespace(name=name, event=event, selection=selection, bg=bg,
                                 owner=np.repeat(np.arange(len(bg)), 256),
                                 keys=range(len(bg)), const=[float(row["twin_expected"])])
        output.append(Likelihood(record))
    return output


def prepare_disks(work):
    # Use only the temporary output directory for all disk curves and new tables.
    disks.R = work
    disks.curves.cache_clear()
    disks.prepare()
    for filename in ("tracks.csv", "disk_summary.csv"):
        actual = read(work/filename)
        reference = read(R/filename)
        require(len(actual) == len(reference), filename)
        for x, y in zip(actual, reference):
            require(x.keys() == y.keys(), filename)
            for k, v in x.items():
                if k == "model":
                    require(y[k] == v, filename)
                else:
                    np.testing.assert_allclose(float(v), float(y[k]), atol=1e-7, rtol=1e-6)


def refit(work, extended):
    prepare_disks(work)
    inputs = terms()
    reference = {(r["feature"], r["band"], r["sample"]):r for r in read(R/"amplitudes.csv")}
    tasks = MAIN if extended else [
        ("fixed", "planet"), ("small_grains", "planet"), ("grown_grains", "planet"),
        ("early", "planet"), ("fixed", "heavy"), ("fixed", "jupiter")]
    results = []
    for feature, band in tasks:
        for model in inputs:
            model.template(feature, band)
        families = [inputs[1:]] if band == "jupiter" else [inputs[:1], inputs[1:], inputs]
        for family in families:
            joint = Joint(*family)
            ref = reference[feature, band, joint.label]
            row = joint.report(interval=np.isfinite(float(ref["lower"])))
            require(row["n"] == int(ref["n"]), (feature, band))
            for key in ("width", "score0", "slope0", "A", "delta", "doubling", "lower", "upper"):
                np.testing.assert_allclose(row[key], float(ref[key]), rtol=1.e-7,
                                           atol=.003 if key in ("lower","upper","A") else .0005,
                                           equal_nan=True, err_msg=f"{feature} {band} {joint.label} {key}")
            results.append(row)
        print(f"{row['sample']:7s} {feature:14s} {band:8s}  A = {row['A']:.3f}  "
              f"doubling = {row['doubling']:+.4f}", flush=True)
    if extended:
        require(len(reference) == len(results), "Missing comparison")
    save(work/"amplitudes.csv", results)
    print(f"Verified {len(results)} survey and joint fits.", flush=True)


def power(work):
    # Three independent simulations per scenario. The bootstrap window shifts
    # are reused with separate permutations, as in code/uncertainty.py.
    bank = load(D/"power.npz")
    rows = []
    expected_keys = set()
    for ref in read(R/"power_window_stress.csv"):
        name, feature, band = (ref[k] for k in ("sample","feature","band"))
        prefix = f"{name}__{feature}__{band}__"
        expected_keys.update([prefix+"bins", prefix+"windows"])
        null, alternative, weights = bank[prefix+"bins"]
        shift = bank[prefix+"windows"]
        n = len(shift)
        require(n == int(ref["n"]) == 3000, prefix)
        require((null > 0).all() and (alternative >= 0).all(), prefix)
        np.testing.assert_allclose(alternative.sum(), null.sum(), rtol=1e-10)
        np.testing.assert_allclose(null @ (weights**2), 1., rtol=1e-10)
        gen = rng("stress", feature, band, name)

        def noise(means):
            return (gen.poisson(means, (n, len(null))) - null) @ weights

        cal, test, signal = noise(null), noise(null), noise(alternative)
        cut = np.quantile(cal, .95)
        adjusted = np.quantile(cal-gen.permutation(shift), .95)
        background = test-gen.permutation(shift)
        doubling = signal-gen.permutation(shift)
        row = dict(sample=name, feature=feature, band=band,
                   uncertainty_sd=np.std(shift), fixed_cut=cut, robust_cut=adjusted,
                   uncorrected_false_rate=np.mean(background > cut),
                   adjusted_false_rate=np.mean(background > adjusted),
                   nominal_power=np.mean(signal > cut),
                   adjusted_power=np.mean(doubling > adjusted), n=n)
        for key in row:
            if key not in ("sample", "feature", "band"):
                np.testing.assert_allclose(row[key], float(ref[key]), rtol=1.e-7, atol=1.e-8,
                                           err_msg=f"{prefix}{key}")
        rows.append(row)
        if name == "Gaia+RV" or band == "jupiter":
            print(f"{name:7s} {feature:14s} {band:8s}  power = {row['adjusted_power']:.1%}", flush=True)
    require(expected_keys == set(bank), "Power input mismatch")
    save(work/"power_window_stress.csv", rows)
    print(f"Verified {len(rows)} power simulations.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("fit","power"), help="run one part of the replay")
    parser.add_argument("--all", action="store_true", help="include all 18 feature and mass choices")
    parser.add_argument("--out", type=Path, help="write new tables in a directory that does not exist")
    args = parser.parse_args()
    if args.all and args.only == "power":
        parser.error("--all extends the fit and cannot be combined with --only power")
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp) if args.out is None else args.out.resolve()
        if args.out is not None:
            dest.mkdir(parents=True, exist_ok=False)
        if args.only != "power":
            refit(dest, args.all)
        if args.only != "fit":
            power(dest)
        if args.out:
            print("Results written to", dest)


if __name__ == "__main__":
    main()
